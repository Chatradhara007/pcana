# GUIDE — what all of this is, and how to actually run it

Plain version. No maths.

---

## Part 1: What the files are

Think of it as a machine with four stages. Reads go in, one number comes out.

### The engine (`pcana/`) — you probably never edit these

| File | What it does, in one sentence |
|---|---|
| `pairhmm.py` | Given a stretch of reference DNA and one read, computes how well they match — but summing over *all* possible ways to line them up, not just the best one. This is the only real algorithm in the repo. |
| `emissions.py` | Four different opinions about "how likely is the sequencer to slip here?" E0 = never think about it. E1 = trust the basecaller's quality scores. E2 = use a lookup table of homopolymer error rates. E3 = a slot for your transformer. Swapping between them is a one-word change. |
| `posterior.py` | **The important one.** Takes a pile of reads at one homopolymer and asks: how confident are we about the true length of this run? Output is ρ — a number from 0 (certain) to ~1 (no idea). |
| `tracts.py` | Scans a chromosome and finds all the long homopolymers, repeats, and clean control regions. Just bookkeeping. |
| `marginalize.py` | Stage 3 plumbing. Turns "posterior over tract lengths" into "posterior over peptides", so you can average a BigMHC score over it. Currently has a fake predictor in it. |
| `stats.py` | Error bars and significance tests. Your paper says "no result reported without an interval" — this is what enforces that. |
| `simulate.py` | Fake reads for testing. Never for results. |

### The scripts you actually run

| Script | What you use it for |
|---|---|
| `00_validate.py` | "Is my code broken?" Run first, always. 6 checks, ~40 seconds. |
| `01_demo_synthetic.py` | Table III on **fake** data. Use it to see what the output looks like before wrestling with real files. |
| `02_regime_sweep.py` | "Under what conditions could this method possibly help?" Varies coverage and purity and reports where ρ is big enough to matter. |
| `03_extract_loci.py` | **The bridge to real data.** Reads a BAM + a truth VCF, spits out `loci.npz`. |
| `04_analyze_loci.py` | Takes `loci.npz` and prints Table III with error bars and a verdict. |

The last two are the pair that matter. Everything else is scaffolding.

---

## Part 2: Run it on real data

### Start with HG002, not COLO829

Your draft plans to run Table III on COLO829. Two problems:

1. **The COLO829 truth set is structural variants only** — 68 validated SVs from Valle-Inclan et al. It contains essentially no small homopolymer indels, which is exactly what Table III needs. You would have nothing to put in the "genuine" row.
2. **Remark 4 already permits the alternative.** You wrote that HG002 is invalid for neoepitope work but "may legitimately be used for alignment-level evaluation only." Table III *is* an alignment-level measurement — it's about ρ, not about peptides. So HG002 is not a compromise here, it's the correct choice, and you've already justified it in the paper.

HG002 also has the best small-indel truth set that exists (GIAB v4.2.1), it covers homopolymers, and it ships with the high-confidence BED that Table III cannot be interpreted without.

Bring COLO829 (or HCC1395, which unlike COLO829 does have a somatic small-variant truth set) back in at Stage 3, when peptides enter the picture.

### The four things you need

Nothing needs basecalling. ONT publishes reads already aligned.

**1. The reads (BAM).** ONT Open Data, public S3, no login:
```
s3://ont-open-data/giab_2023.05/analysis/variant_calling/hg002_sup_60x/hg002.haplotagged.bam
```
R10.4.1, kit14, dorado SUP, 60×, aligned to GRCh38. There's a newer release at `s3://ont-open-data/giab_2025.01/` — check which is current.

**Do not download the whole thing.** It's well over 100 GB. Stream one chromosome:
```bash
BAM=https://ont-open-data.s3.amazonaws.com/giab_2023.05/analysis/variant_calling/hg002_sup_60x/hg002.haplotagged.bam
samtools view -b -o hg002.chr20.bam $BAM chr20
samtools index hg002.chr20.bam
```
That's a few GB and it works over the network because the index lets samtools seek. This is the single biggest time-saver in the whole project.

**2. The truth VCF and high-confidence BED.** GIAB v4.2.1 for HG002, from the NIST GIAB FTP. You want both the `.vcf.gz` and the `_benchmark_noinconsistent.bed` (name varies by release — grab whatever BED ships alongside).

**3. The reference genome.** GRCh38, same version the BAM was aligned to. Must match or nothing lines up.

**4. `samtools` and `pysam`.** `pip install pysam`, and samtools from conda/apt.

### The actual commands

```bash
# 0. sanity check the code
python scripts/00_validate.py

# 1. see what the output looks like, on fake data, in 30 seconds
python scripts/01_demo_synthetic.py --n-loci 20 --require-call

# 2. pull real loci out of the BAM (start with one chromosome)
python scripts/03_extract_loci.py \
    --ref GRCh38.fa \
    --bam hg002.chr20.bam \
    --truth-vcf HG002_GRCh38_v4.2.1.vcf.gz \
    --mask-bed HG002_GRCh38_v4.2.1_benchmark.bed \
    --chroms chr20 \
    --out loci.chr20.npz

# 3. Table III
python scripts/04_analyze_loci.py --loci loci.chr20.npz --model E2 --require-call
```

Step 2 is the slow one — maybe 20–60 minutes for chr20 depending on depth. Step 3 is a few minutes for a few hundred loci.

Then repeat step 3 with `--model E1` and `--model E0`. That comparison **is** your A1 ablation, and it's the one your own falsification criterion 3 says could kill the transformer. You get it for free, before building anything.

### The one thing that will silently ruin your results

Skip `--mask-bed` and your "artifact" row fills up with real variants that GIAB simply didn't call because the region wasn't confidently assessed. Table III then compares real variants to real variants and means nothing. The script warns you, but it won't stop you.

---

## Part 3: Reading the output

You get three numbers with error bars:

```
Locus class                        Median rho          IQR              95% CI     n
Homopolymer artifact (>= 8 bp)         0.0107   [0.0093, 0.0754]  [0.0088, 0.0969]   6
Genuine frameshift indel               0.0000   [0.0000, 0.0000]  [0.0000, 0.0000]   6
Clean high-complexity control          0.0081   [0.0081, 0.0081]  [0.0081, 0.0081]   6
```

**Row 1 must be clearly bigger than row 2.** That's the whole hypothesis. ρ is "how much doubt is left after looking at the reads." Your method can only act on doubt. If artifacts are called just as confidently as real variants, then by Proposition 1 your method returns exactly what minimap2 already returns, and there's nothing to publish about it.

Row 3 is the control. If it's as high as row 1, ρ isn't measuring homopolymer ambiguity — it's measuring something generic like "not enough coverage", and the comparison is invalid.

**Statistical significance is not the finish line.** The example above says "PRECONDITION HOLDS" at p = 0.015 — but ρ is 0.011. Proposition 2 says marginalisation can only reorder candidates whose presentation scores differ by less than the sum of their residual masses. With ρ ≈ 0.011, that's a window of about 0.02 on a 0–1 score. Real BigMHC scores are spread much wider than that. So a *statistically* real effect can still be *numerically* incapable of moving precision@20.

The script prints this calculation for you. Do it before committing to Stage 3.

---

## Part 4: Presenting it

**If row 1 ≫ row 2 and ρ is large (say > 0.1):** you have Table III, the precondition holds, and you're licensed to build Stage 3. The paper stays as written.

**If the effect is real but tiny:** the honest paper is narrower and still publishable — "alignment-posterior propagation is measurable but bounded below what would change candidate ranking at realistic coverage." That's a negative result with a mechanism and a number attached, which is worth more than a vague positive. Your Limitation 1 moves to the abstract.

**If it fails outright:** you report it. Section VI-E already commits you to this in writing, which was the right call — you've pre-registered a way to be wrong, and following through is the thing that makes the pre-registration mean anything.

Whichever it is, put the `--model E0/E1/E2` comparison in the same table. It answers "does context-aware error modelling help?" independently of whether marginalisation helps, so you get a result even in the failure case.

### Two edits to make to the paper regardless

- **Section III:** define ρ over equivalence classes of paths, not individual paths (see README). As written it's ≈ 1 everywhere and Table III is three rows of 1.0.
- **Section VI-A:** COLO829's public truth set is SV-only. Either move Table III to HG002 (which Remark 4 already allows) or switch the somatic reference to HCC1395/SEQC2, which does have small-variant truth.

### What to show people

Table III with error bars, plus one scatter plot: ρ on the y-axis, homopolymer tract length on the x-axis, coloured by locus class. If your hypothesis is right, that plot shows artifact points climbing away from genuine points as tracts get longer past ~10 bp. That single figure carries the whole argument, and `scripts/05_make_figures.py`
generates it directly from `table3.json`, along with a LaTeX version of Table III
you can paste into Section VII.
