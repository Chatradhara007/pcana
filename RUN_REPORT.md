# Run report — full pipeline on real HG002 data

Steps 0–5 executed end to end on real reads, not synthetic. Every number below
came out of the scripts in this repo unmodified; only `scripts/download_data.sh`
and `.gitignore` were added.

Run date: 2026-07-28. Python 3.11.15, numpy 2.4.6, scipy 1.17.1, pysam 0.24.0.

---

## Datasets downloaded

| What | Source | Size |
|---|---|---|
| Reads | `ont-open-data` S3, `giab_2023.05/.../hg002_sup_60x/hg002.haplotagged.bam`, sliced to chr20 over the BAM index | 4.5 GB, 392,093 reads |
| Truth VCF + index | GIAB S3, `release/AshkenazimTrio/HG002_NA24385_son/NISTv4.2.1/GRCh38/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz` | 150 MB |
| High-confidence BED | same prefix, `..._benchmark_noinconsistent.bed` | 11 MB |
| Reference | 1000 Genomes S3 `GRCh38_full_analysis_set_plus_decoy_hla.fa`, chr20 extracted by byte range off the `.fai` | 63 MB |

The full BAM is 205 GB; slicing chr20 over the network index took 9 minutes.

The NIST GIAB FTP host (`ftp-trace.ncbi.nlm.nih.gov`) and UCSC
(`hgdownload.soe.ucsc.edu`) named in `GUIDE.md` were unreachable from this
environment. The S3 URLs above are the official mirrors of the same files.

**Reference/BAM consistency is checked, not assumed.** chr20 md5 =
`b18e6c531b0bd70e949a7fc20859cb01`, which matches the `M5` tag in the BAM
header's `@SQ` line for chr20. The BAM was aligned against
`GCA_000001405.15_GRCh38_no_alt_analysis_set.fna` with `minimap2 -ax map-ont`;
chr20 is byte-identical between that and the full analysis set used here.
`download_data.sh` fails loudly on a mismatch.

---

## Steps 0–2 (no downloads)

- **Step 0 `00_validate.py` — 6/6 checks passed.** Includes C5, ρ = 1 − 1/|K|
  with no reads, and C4, the Proposition 1 bound.
- **Step 1 `01_demo_synthetic.py`** — synthetic Table III, precondition fails,
  p = 0.57. `results/demo_table3.json`.
- **Step 2 `02_regime_sweep.py`** — **0/18 cells actionable** across
  depth × VAF × error scale. `results/regime.json`.
- `pytest -q` — 2 passed.

---

## Step 3 — locus extraction

```
python scripts/03_extract_loci.py --ref data/GRCh38.chr20.fa \
    --bam data/hg002.chr20.bam \
    --truth-vcf data/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    --mask-bed data/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
    --chroms chr20 --out data/loci.chr20.npz
```

500 artifact, 500 genuine, 316 control loci (`--mask-bed` supplied, so artifact
loci are restricted to regions GIAB actually interrogated). Median depth 51–54×.

---

## Step 4 — Table III, real data

`--model E2 --require-call --mode diploid`, 300 loci/class, BCa 10⁴ resamples.

| Locus class | Median ρ | IQR | 95% CI | n | med depth |
|---|---|---|---|---|---|
| Homopolymer artifact (≥ 8 bp) | 0.0017 | [0.0000, 0.0963] | [0.0006, 0.0074] | 250 | 54 |
| Genuine frameshift indel | 0.0048 | [0.0000, 0.0947] | [0.0016, 0.0127] | 287 | 52 |
| Clean high-complexity control | 0.1263 | [0.0021, 0.1784] | [0.0668, 0.1527] | 234 | 51 |

**Falsification criterion 1: PRECONDITION FAILS.** Median ρ difference
(artifact − genuine) = **−0.0031**, permutation p = **0.2417**. The difference
runs the wrong way and is not significant.

Two independent reasons the result is negative, not merely null:

1. **Artifacts are not more ambiguous than genuine variants.** Row 1 is not
   bigger than row 2 — it is smaller. By Proposition 1, PCANA returns what
   minimap2 already returns at these loci.
2. **The control row invalidates the comparison anyway.** ρ at clean
   high-complexity controls is 0.126 — an order of magnitude *above* both
   homopolymer rows. Per `GUIDE.md` §3: "If it's as high as row 1, ρ isn't
   measuring homopolymer ambiguity — it's measuring something generic … and the
   comparison is invalid." At 51× ONT SUP data the homopolymer posteriors are
   sharp and the residual mass sits somewhere else entirely.

`results/fig_rho_vs_tract.png` shows this directly: the artifact and genuine
clouds are superimposed at every tract length from 8 to 21 bp, with no
divergence past ~10 bp.

---

## Step 4 repeated — falsification criterion 3 (error-model ablation)

| Model | ρ artifact | ρ genuine | ρ control | diff | p | verdict |
|---|---|---|---|---|---|---|
| E0 static | 0.0070 (n=219) | 0.0054 (n=282) | 0.1695 (n=52) | +0.0017 | 0.7334 | fails |
| E1 phred | 0.0012 (n=235) | 0.0011 (n=285) | 0.1563 (n=234) | +0.0001 | 0.8037 | fails |
| E2 homopolymer | 0.0017 (n=250) | 0.0048 (n=287) | 0.1263 (n=234) | −0.0031 | 0.2417 | fails |

All three fail. Context-aware error modelling does not rescue the precondition,
and the ranking between E0/E1/E2 is not stable in sign — which is itself the
answer to falsification criterion 3, obtained before any transformer was built.

One asymmetry worth noting: E0 called only 52/300 control loci versus 234/300
for E1 and E2, so its control row is a different, much smaller sample and is not
comparable to the other two.

---

## Step 4 repeated — control-class diagnostic

Follow-up run after inspecting the extracted loci: step 4 re-run with the
control class restricted to loci whose hypothesis set actually contains the
reference (`window[start:end] == base × k_ref`). Artifact and genuine classes
untouched. `results/table3_validctl.json`.

| control set | n | spurious call rate |
|---|---|---|
| all controls, as shipped | 316 | 234/300 (78%) |
| well-formed controls only | 70 | **0/70** |

246/316 control loci (78%) are malformed — see `ANALYSIS.md` §F2. The artifact
and genuine rows are identical between the two runs.

---

## Step 5 — figures

- `results/fig_rho_vs_tract.png` — ρ vs tract length, coloured by class.
- `results/fig_rho_distribution.png` — the same data as distributions.
- `results/table3.tex` — booktabs Table III for Section VII.

---

## What this means for the paper

> **Read [`ANALYSIS.md`](ANALYSIS.md) before acting on the verdict below.** The
> raw "PRECONDITION FAILS" result is confounded by tract length: genuine loci
> have systematically longer tracts (median 13 bp vs 10 bp) and ρ rises with
> tract length. After 1:1 matching on tract length the effect reverses to the
> predicted sign in all three error models — though it stays small (+0.001 to
> +0.007) and only marginally significant. The paragraphs below record what the
> scripts print as shipped, not the corrected interpretation.


The README pre-registered this outcome: *"Be prepared for Table III to fail, and
decide now what you write if it does."* It failed, on real 60× ONT SUP HG002
data, on the chromosome the GUIDE nominated, with the high-confidence mask
applied. Section VI-E commits to reporting it.

The honest fallback the README already drafted is the one the data supports:
alignment-posterior propagation is measurable but bounded well below what would
change candidate ranking. With median ρ ≈ 0.002 at artifact loci, Proposition 2
gives a reorderable window of ~0.004 on a 0–1 presentation score — far narrower
than real BigMHC score spreads. Limitation 1 moves to the abstract.

Two caveats on scope, both cheap to close:

- **chr20 only.** 500 loci per class from one chromosome. Rerunning with
  `CHROM=chr1` costs one download and one overnight run; the extraction and
  analysis code is chromosome-agnostic.
- **HG002 is germline.** Per Remark 4 that is legitimate for an alignment-level
  measurement like Table III, which is what this is. It says nothing about the
  somatic setting, which is Stage 3's problem.

Neither caveat is likely to reverse a result where the effect points the wrong
way and the control row is 25× the artifact row.
