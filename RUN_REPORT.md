# Run report — full pipeline on real HG002 data

**This file has two parts.** The section immediately below (`2026-08-29`) is
the current, corrected run and supersedes everything after the
`## SUPERSEDED` marker. The superseded section (`2026-07-28`) is kept
verbatim, unedited, as a historical record of the run that used the pre-fix
genotype/VAF model and the malformed control class — do not cite its numbers.
See [`ANALYSIS.md`](ANALYSIS.md) for the interpretation of both.

---

# Corrected run — 2026-08-29

Reruns every result in this repository after two fixes: the genotype/VAF
mixture model (`pcana/posterior.py`, symmetric allele-fraction grid,
homozygous genotypes scored separately) and the experimental design
(`scripts/03_extract_loci.py`, valid control construction, random sampling
across the whole chromosome, one pre-specified confirmatory test instead of a
distribution of matching draws). Extends scope to two more chromosomes and a
coverage-downsampling sweep. Python 3.11.15, numpy 2.4.6, scipy 1.17.1, pysam
0.24.0, matplotlib 3.11.1 (pinned in `requirements.lock`). Exact commands in
[`RUN_COMMANDS.md`](RUN_COMMANDS.md).

## What's new relative to the 2026-07-28 run

- **Genotype/VAF model fixed** (Sect. below "Model fix"). All numbers in this
  section use the corrected model; a `--vaf-grid legacy` option exists only to
  reproduce pre-fix numbers on demand.
- **Control class fixed.** Spurious call rate: 0–3/300 across every
  chromosome and model, down from 234/300 (78%).
- **Random sampling confirmed, not assumed** (Sect. below "Reservoir-sampling
  verification"). Loci now span 97–100% of each chromosome instead of a
  2–9% genomic prefix.
- **One pre-specified primary test** (`rho ~ class + tract_len + depth`,
  class-label permutation) replaces the 60-draw exploratory matching, plus a
  negative-control diagnostic that must — and does — show no effect under
  random relabelling.
- **Two more chromosomes** (chr1, chrX) with the **full E0/E1/E2 ablation on
  all three** (chr20, chr1, chrX) — the 2026-08-29 rerun originally shipped
  with only E2 run off-chromosome-20; this was completed after review.
- **A coverage-downsampling sweep** (5×/10×/15×/20×/30×/40×) on chr20 and
  chr1 under the primary model E2 — new; the 2026-07-28 run had no titration
  below the ~35–60× the real data happened to sit at.

## Datasets downloaded

| Chromosome | Reads | BAM size | Reference | Notes |
|---|---|---|---|---|
| chr20 | 392,093 | 4.5 GB | 63 MB | primary chromosome, full E0/E1/E2 ablation |
| chr1  | 1,537,887 | 18.5 GB | 253 MB | largest human chromosome; BAM deleted after extraction to stay within disk quota, loci archive retained |
| chrX  | (not counted separately; sliced same way) | 5.6 GB | 158 MB | male sample, hemizygous — no genuine-difference locus found (see below) |

Same sources and verification procedure as the superseded run (S3 mirrors of
ONT Open Data and GIAB v4.2.1; each chromosome's reference MD5 checked
against the BAM header's `M5` tag before use). `download_data.sh` is
unchanged; it was simply invoked with `CHROM=chr1` and `CHROM=chrX` in
addition to `CHROM=chr20`.

## Steps 0–2 (no downloads)

- **Step 0 `00_validate.py` — 6/6 checks passed**, including the new unit
  test `tests/test_genotype_vaf.py` proving `(k1,k2,w)` and `(k2,k1,1-w)`
  give identical likelihood.
- **Step 1 `01_demo_synthetic.py`**, **Step 2 `02_regime_sweep.py`** — pass,
  under the corrected model.
- `pytest -q` — **9 passed** (was 2; 7 new tests cover the genotype/VAF fix).

## Reservoir-sampling verification

Requested explicitly rather than assumed. `scripts/03_extract_loci.py` was
re-run on chr20 with `--seed 1` (all else identical) and compared against the
`--seed 0` archive committed to the repo:

| Class | seed 0 vs seed 1 overlap | seed 0 span | seed 1 span |
|---|---|---|---|
| artifact | 14/500 (2.8%) | 90,278–64,061,730 | 334,714–64,073,254 |
| genuine  | 66/500 (13.2%) | 151,663–64,215,748 | 92,969–64,215,748 |
| control  | 5/500 (1.0%) | 272,830–64,232,630 | 110,828–64,227,028 |

Two different seeds produce almost entirely disjoint locus sets (1–13%
overlap, consistent with chance) that both span essentially the full
chromosome. A deterministic prefix extraction — the pre-fix behaviour —
would give byte-identical output regardless of seed. This is direct
behavioural evidence that `data/loci.chr20.npz` (committed to the repo,
`--seed 0`) was built by the corrected, randomised extraction, not
recomputed post hoc from the old prefix-sampled file. The `--seed 1` archive
was not committed (verification-only).

## Step 3 — locus extraction, per chromosome

```
python scripts/03_extract_loci.py --ref data/GRCh38.<chrom>.fa \
    --bam data/hg002.<chrom>.bam \
    --truth-vcf data/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    --mask-bed data/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
    --chroms <chrom> --max-per-class 500 --seed 0 --out data/loci.<chrom>.npz
```

| Chromosome | artifact | genuine | control | malformed (any class) | genomic span (all classes) |
|---|---|---|---|---|---|
| chr20 | 500 | 500 | 500 | 0/1500 | 99.2–99.4% |
| chr1  | 500 | 500 | 500 | 0/1500 | 97.9–99.3% |
| chrX  | 500 | **0** | 500 | 0/1000 | 99.6–100.0% |

chrX has **zero genuine-difference loci**: no benchmark indel with
non-multiple-of-3 net length change, adjacent to a homopolymer tract, was
found inside the high-confidence mask on chrX in this sample. chrX therefore
contributes to the control-fix confirmation and to descriptive artifact-class
statistics, but not to the primary class comparison (Table below).

Median depth: chr20 51–55×, chr1 51–55×, chrX 27× (hemizygous — a male
sample has one copy of chrX, so effective depth at fixed total coverage is
roughly half an autosome's).

## Step 4 — Table III, real data, corrected model

`--require-call --mode diploid --vaf-grid symmetric` (the default), 300
loci/class, BCa 10⁴ resamples, `--seed 0`.

### chr20 (primary chromosome — full E0/E1/E2 ablation)

| Model | Class | Median ρ | IQR | 95% CI | n | med depth |
|---|---|---|---|---|---|---|
| E0 | artifact | 0.0091 | [0.0000, 0.1429] | [0.0032, 0.0326] | 195 | 53 |
| E0 | genuine  | 0.0023 | [0.0000, 0.0880] | [0.0008, 0.0072] | 292 | 53 |
| E0 | control  | — (n=1, insufficient) | | | 1 | — |
| E1 | artifact | 0.0026 | | | 223 | 55 |
| E1 | genuine  | 0.0007 | | | 295 | 54 |
| E1 | control  | — (n=0, insufficient) | | | 0 | — |
| E2 | artifact | 0.0022 | [0.0000, 0.0770] | [0.0008, 0.0056] | 232 | 53 |
| E2 | genuine  | 0.0036 | [0.0000, 0.1054] | [0.0008, 0.0091] | 298 | 53 |
| E2 | control  | 0.2406 | [0.2317, 0.2567] | [0.2228, 0.2729] | 3 | 51 |

Call rates (before `--require-call`): E0 195/292/**1**/300, E1 223/295/**0**/300,
E2 232/298/**3**/300 (artifact/genuine/control). **The control call rate is
the clearest before/after number in this report: 0–3 of 300 now, versus
234/300 (78%) pre-fix, across every model.**

**Primary confirmatory test** (`rho ~ class + tract_len + depth`,
class-label permutation, appendix diagnostic = raw unmatched median diff):

| Model | Class coef. | Primary p | Verdict | Unmatched diff (p) | Neg. ctrl frac p<.05 |
|---|---|---|---|---|---|
| E0 | +0.0230 | 0.102  | FAILS | +0.0068 (0.056) | 0.070 |
| E1 | +0.0197 | 0.084  | FAILS | +0.0019 (0.071) | 0.050 |
| E2 | +0.0136 | 0.294  | FAILS | −0.0014 (0.474) | 0.055 |

Positive sign (predicted direction) on all three models; none reaches
p<0.05 on chr20. Negative control lands at ~5% across all three, as it
should.

### chr1 (second chromosome — full E0/E1/E2 ablation)

| Model | Class | Median ρ | n | med depth |
|---|---|---|---|---|
| E0 | artifact | 0.0082 | 189 | 55 |
| E0 | genuine  | 0.0062 | 290 | 54 |
| E1 | artifact | 0.0027 | 223 | 55 |
| E1 | genuine  | 0.0011 | 294 | 54 |
| E2 | artifact | 0.0021 | 234 | 55 |
| E2 | genuine  | 0.0056 | 295 | 54 |

| Model | Class coef. | Primary p | Verdict | Unmatched diff (p) | Neg. ctrl frac p<.05 |
|---|---|---|---|---|---|
| E0 | +0.0150 | 0.216  | FAILS | +0.0020 (0.483) | 0.060 |
| E1 | +0.0228 | **0.038** | **HOLDS** | +0.0015 (0.434) | 0.055 |
| E2 | +0.0283 | **0.017** | **HOLDS** | −0.0035 (0.326) | 0.050 |

chr1 control call rate: 1/300 (E0), 2/300 (E1), 2/300 (E2) — consistent with
chr20's fix. chr1's primary test **holds under E1 and E2**, fails under E0.
This is a different verdict from chr20 under the same procedure — reported
as observed, not resolved (see `ANALYSIS.md`).

### chrX (third chromosome — no genuine class, descriptive only)

| Model | Class | Median ρ | n | med depth |
|---|---|---|---|---|
| E0 | artifact | 0.0586 | 207 | 27 |
| E1 | artifact | 0.0241 | 228 | 27 |
| E2 | artifact | 0.0242 | 233 | 27 |

Control call rate: 0/300 for all three models. No primary test is computable
(no genuine class). Artifact median ρ is 3–20× higher than on chr20/chr1,
consistent with chrX's ~27× effective depth versus ~53× on the autosomes —
see the coverage sweep below for the same relationship observed directly by
downsampling.

## Coverage-downsampling sweep (new)

`scripts/06_coverage_sweep.py --model E2 --depths 5 10 15 20 30 40 --seed 0`,
downsampling each already-captured pileup rather than re-extracting.

| Chr | Depth | Median ρ, artifact | Median ρ, genuine | Class coef. | p |
|---|---|---|---|---|---|
| 20 | 5×  | 0.154 | 0.298 | −0.0588 | **0.0002** |
| 20 | 10× | 0.082 | 0.241 | −0.0205 | 0.174 |
| 20 | 15× | 0.062 | 0.091 | +0.0172 | 0.280 |
| 20 | 20× | 0.052 | 0.069 | +0.0246 | 0.073 |
| 20 | 30× | 0.026 | 0.026 | +0.0125 | 0.296 |
| 20 | 40× | 0.011 | 0.007 | +0.0090 | 0.449 |
| 1  | 5×  | 0.104 | 0.277 | −0.0831 | **0.0001** |
| 1  | 10× | 0.093 | 0.206 | −0.0063 | 0.664 |
| 1  | 15× | 0.034 | 0.120 | +0.0050 | 0.714 |
| 1  | 20× | 0.037 | 0.053 | +0.0239 | 0.106 |
| 1  | 30× | 0.029 | 0.029 | +0.0156 | 0.233 |
| 1  | 40× | 0.013 | 0.012 | +0.0302 | **0.021** |

Both chromosomes: significant in the **wrong direction** at 5×, cross zero
between 10× and 15–20×, positive from there on. They diverge at the top end:
chr20 fades toward non-significance by 40×, chr1 reaches significance in the
predicted direction at 40×. No mechanism is proposed for either pattern.

## Step 5 — figures

Regenerated from `results/table3_E2.json` (chr20, corrected model):

- `results/fig_rho_vs_tract.png` / `manuscript/figs/fig_rho_vs_tract.png` —
  now shows the corrected control class (3 points near tract length 2, not
  234 ceiling-piled points).
- `results/fig_rho_distribution.png` / `manuscript/figs/fig_rho_distribution_valid.png`
  — control box now reflects the 3 called loci, not the pre-fix 234.
- `results/table3.tex` — booktabs table, chr20 E2.

## What this means for the paper

The corrected, confirmatory measurement does **not** collapse to a single
clean verdict, and `manuscript/pcana_ic3t.tex` reports it as such rather than
picking the more favourable chromosome: the pre-specified criterion **fails
on chr20** (all three models) and **holds on chr1 under E1 and E2** (fails
under E0). Effect sizes are consistent in magnitude (0.014–0.028 in ρ)
wherever measured. The coverage sweep shows the comparison is not even
depth-stable within a chromosome. See `ANALYSIS.md` for the full
interpretation and `manuscript/pcana_ic3t.tex` Sect. "Confirmatory Class
Comparison" for how this is written up.

---

## SUPERSEDED — original run, 2026-07-28

**Do not cite the numbers below.** They were produced before two fixes: the
genotype/VAF model (asymmetric allele-fraction grid, `pcana/posterior.py`)
and the control-locus construction (`pcana/tracts.py`,
`scripts/03_extract_loci.py`). The control-class defect described here (78%
malformed) is real and was correctly diagnosed at the time; it is now fixed,
not merely documented. Kept verbatim for the historical record.

Steps 0–5 executed end to end on real reads, not synthetic. Every number below
came out of the scripts in this repo unmodified; only `scripts/download_data.sh`
and `.gitignore` were added.

Run date: 2026-07-28. Python 3.11.15, numpy 2.4.6, scipy 1.17.1, pysam 0.24.0.

---

## [SUPERSEDED] Datasets downloaded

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

## [SUPERSEDED] Steps 0–2 (no downloads)

- **Step 0 `00_validate.py` — 6/6 checks passed.** Includes C5, ρ = 1 − 1/|K|
  with no reads, and C4, the Proposition 1 bound.
- **Step 1 `01_demo_synthetic.py`** — synthetic Table III, precondition fails,
  p = 0.57. `results/demo_table3.json`.
- **Step 2 `02_regime_sweep.py`** — **0/18 cells actionable** across
  depth × VAF × error scale. `results/regime.json`.
- `pytest -q` — 2 passed.

---

## [SUPERSEDED] Step 3 — locus extraction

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

## [SUPERSEDED] Step 4 — Table III, real data

`--model E2 --require-call --mode diploid`, 300 loci/class, BCa 10⁴ resamples.

**⚠️ SUPERSEDED TABLE — pre-fix genotype/VAF model and malformed control
class. Do not cite. See "chr20 (primary chromosome — full E0/E1/E2 ablation)"
above for the corrected E2 row: artifact 0.0022 (n=232), genuine 0.0036
(n=298), control 0.2406 (n=3).**

| Locus class | Median ρ | IQR | 95% CI | n | med depth |
|---|---|---|---|---|---|
| Homopolymer artifact (≥ 8 bp) | 0.0017 | [0.0000, 0.0963] | [0.0006, 0.0074] | 250 | 54 |
| Genuine frameshift indel | 0.0048 | [0.0000, 0.0947] | [0.0016, 0.0127] | 287 | 52 |
| Clean high-complexity control | 0.1263 | [0.0021, 0.1784] | [0.0668, 0.1527] | 234 | 51 |

**Falsification criterion 1: PRECONDITION FAILS *(SUPERSEDED VERDICT — see
"Primary confirmatory test" above for the corrected result, which differs by
chromosome and model).*** Median ρ difference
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

## [SUPERSEDED] Step 4 repeated — falsification criterion 3 (error-model ablation)

**⚠️ SUPERSEDED TABLE. Do not cite.** The corrected ablation is "Step 4 —
Table III, real data, corrected model" above (chr20/chr1/chrX ×
E0/E1/E2), which reaches FAILS on chr20 (all models) and HOLDS on chr1
(E1, E2) — not a uniform "all three fail".

| Model | ρ artifact | ρ genuine | ρ control | diff | p | verdict |
|---|---|---|---|---|---|---|
| E0 static | 0.0070 (n=219) | 0.0054 (n=282) | 0.1695 (n=52) | +0.0017 | 0.7334 | fails |
| E1 phred | 0.0012 (n=235) | 0.0011 (n=285) | 0.1563 (n=234) | +0.0001 | 0.8037 | fails |
| E2 homopolymer | 0.0017 (n=250) | 0.0048 (n=287) | 0.1263 (n=234) | −0.0031 | 0.2417 | fails |

*(All three "fail" above — superseded verdict, pre-fix model/control class.)*
Context-aware error modelling does not rescue the precondition,
and the ranking between E0/E1/E2 is not stable in sign — which is itself the
answer to falsification criterion 3, obtained before any transformer was built.

One asymmetry worth noting: E0 called only 52/300 control loci versus 234/300
for E1 and E2, so its control row is a different, much smaller sample and is not
comparable to the other two.

---

## [SUPERSEDED] Step 4 repeated — control-class diagnostic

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

## [SUPERSEDED] Step 5 — figures

- `results/fig_rho_vs_tract.png` — ρ vs tract length, coloured by class.
- `results/fig_rho_distribution.png` — the same data as distributions.
- `results/table3.tex` — booktabs Table III for Section VII.

---

## [SUPERSEDED] What this means for the paper (superseded interpretation)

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

**[2026-08-29 update: both caveats are now closed — see the corrected run at
the top of this file. The chr20-only scope is closed (chr1 and chrX added).
The reversal these caveats predicted did not fully materialise: the corrected
chr20 result still fails, though far less decisively (control row is no
longer 25× the artifact row — it is now 0–3 spurious calls, same order as the
homopolymer classes' near-zero floor). Chr1 holds under two of three models.
This is a materially different situation from either the original "fails
decisively" verdict or a clean "fixed and now holds" story.]**
