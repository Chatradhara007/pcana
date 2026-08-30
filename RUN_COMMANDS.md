# Exact commands for the corrected submission

Environment: Python 3.11.15, dependencies pinned in [`requirements.lock`](requirements.lock)
(`pip install -r requirements.lock`). All commands below assume the repo root
as the working directory and `data/` populated by `scripts/download_data.sh`.

## 0. Setup

```
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.lock
```

## 1. Validation suite (no data required)

```
python scripts/00_validate.py
python scripts/01_demo_synthetic.py
python scripts/02_regime_sweep.py
python -m pytest -q
```

## 2. Download real data

```
CHROM=chr20 ./scripts/download_data.sh
CHROM=chr1  ./scripts/download_data.sh
CHROM=chrX  ./scripts/download_data.sh
```

## 3. Extract loci (reservoir-sampled, reference-in-hypothesis-set enforced)

Per chromosome, e.g. chr20:

```
python scripts/03_extract_loci.py \
    --ref data/GRCh38.chr20.fa --bam data/hg002.chr20.bam \
    --truth-vcf data/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    --mask-bed data/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
    --chroms chr20 --max-per-class 300 --seed 0 --out data/loci.chr20.npz
```

Repeat for chr1 and chrX with matching `--ref`/`--bam` files and `--out`.

**Provenance is embedded in the archive itself, not only recorded here.**
Every `.npz` written by `03_extract_loci.py` carries a `meta` record
(`--seed`, `--chroms`, `--max-per-class`, `--min-tract`, `--flank`, the
source filenames, the git commit the script ran from, and a UTC
timestamp), so `--seed 0` used to produce `data/loci.{chr20,chr1,chrX}.npz`
is verifiable from the file alone, not just from this document:

```
python3 -c "import numpy as np; print(np.load('data/loci.chr20.npz', allow_pickle=True)['meta'][0])"
```

The three committed archives were re-extracted with this field after it was
added to the script; each re-extraction was diffed locus-by-locus (`key`
field) against the previously committed archive and confirmed byte-identical
before being committed over it, so the embedded metadata reflects the same
run already reported in `RUN_REPORT.md`/`ANALYSIS.md`, not a new sample.

## 4. E0/E1/E2 analysis, run on all three chromosomes

The full E0/E1/E2 ablation was run on chr20, chr1, and chrX (chrX produces
only the probable-error and control rows -- no genuine-difference locus
satisfied the extraction criterion on chrX in this sample). Actual filenames
used for this submission: `results/table3_{E0,E1,E2}.json` (chr20),
`results/table3_{E0,E1,E2}_chr1.json`, `results/table3_{E0,E1,E2}_chrX.json`.

```
for chrom in chr20 chr1 chrX; do
  suffix=""; [ "$chrom" = "chr20" ] || suffix="_${chrom#chr}"
  for model in E0 E1 E2; do
    python scripts/04_analyze_loci.py --loci data/loci.$chrom.npz --model $model \
        --require-call --max-per-class 300 --seed 0 --workers 4 \
        --json-out results/table3_${model}${suffix}.json
  done
done
```

`--vaf-grid` defaults to `symmetric` (the corrected grid). Pass
`--vaf-grid legacy` only to reproduce pre-fix numbers for comparison; it is
never the default and never the number reported as a result.

## 5. Confirmatory coverage-downsampling sweep (one pre-specified primary model, E2)

Run on chr20 and chr1 (chrX has no genuine class, so the class-comparison
sweep is not meaningful there):

```
python scripts/06_coverage_sweep.py --loci data/loci.chr20.npz --model E2 \
    --depths 5 10 15 20 30 40 --max-per-class 300 --seed 0 --workers 4 \
    --json-out results/coverage_sweep_chr20.json
python scripts/06_coverage_sweep.py --loci data/loci.chr1.npz --model E2 \
    --depths 5 10 15 20 30 40 --max-per-class 300 --seed 0 --workers 3 \
    --json-out results/coverage_sweep_chr1.json
```

## 5b. Reservoir-sampling verification (confirms randomisation, not assumed)

```
python scripts/03_extract_loci.py --ref data/GRCh38.chr20.fa --bam data/hg002.chr20.bam \
    --truth-vcf data/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    --mask-bed data/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
    --chroms chr20 --max-per-class 500 --seed 1 --out /tmp/loci.chr20.seed1.npz
```

Compare the resulting locus `key`s against the committed `--seed 0` archive
(`data/loci.chr20.npz`): overlap should be small (1--13% observed, consistent
with chance) while both samples span nearly the whole chromosome. Identical
output regardless of seed would indicate a deterministic (e.g. prefix-based)
extraction rather than random sampling. See `RUN_REPORT.md`
"Reservoir-sampling verification" for the numbers obtained.

## 6. Reproduce every number in ANALYSIS.md

```
python scripts/analysis_checks.py --results results --loci data/loci.chr20.npz
```

`analysis_checks.py`'s F6/F7 genomic-span percentage is hardcoded to chr20's
length; running it with `--loci data/loci.chr1.npz` or `chrX` gives correct
malformed-locus and base-composition counts (F2, F7) but a meaningless F6
percentage. The chr1/chrX spans quoted in `RUN_REPORT.md` and
`ANALYSIS.md` were computed directly from each locus archive's `pos` field
against the correct chromosome length, not from this script.

## 7. Figures and LaTeX table

```
python scripts/05_make_figures.py --json results/table3_E2.json --outdir results
```

## Configuration values used for this submission

| Setting | Value |
|---|---|
| `--delta` (hypothesis half-width) | 3 |
| VAF grid | symmetric, `{0.10,...,0.90}` for heterozygotes; `w=1` reserved for homozygotes |
| Allele prior `alpha` | 0.02 |
| `--max-per-class` | 300 |
| `--min-depth` | 8 |
| `--seed` | 0 (extraction and analysis) |
| Coverage sweep depths | 5, 10, 15, 20, 30, 40x (chr20 and chr1 only) |
| Chromosomes | chr20 (primary), chr1, chrX (E0/E1/E2 ablation run on all three) |
| Primary confirmatory model | E2 (homopolymer-aware gap cost) |
