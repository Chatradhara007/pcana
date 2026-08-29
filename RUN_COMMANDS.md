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

## 4. E0/E1/E2 analysis (primary chromosome, full coverage, symmetric VAF grid)

```
python scripts/04_analyze_loci.py --loci data/loci.chr20.npz --model E0 \
    --require-call --max-per-class 300 --seed 0 --workers 4 \
    --json-out results/table3_E0.json
python scripts/04_analyze_loci.py --loci data/loci.chr20.npz --model E1 \
    --require-call --max-per-class 300 --seed 0 --workers 4 \
    --json-out results/table3_E1.json
python scripts/04_analyze_loci.py --loci data/loci.chr20.npz --model E2 \
    --require-call --max-per-class 300 --seed 0 --workers 4 \
    --json-out results/table3_E2.json
```

`--vaf-grid` defaults to `symmetric` (the corrected grid). Pass
`--vaf-grid legacy` only to reproduce pre-fix numbers for comparison; it is
never the default and never the number reported as a result.

## 5. Confirmatory coverage-downsampling sweep (one pre-specified primary model, E2)

```
python scripts/06_coverage_sweep.py --loci data/loci.chr20.npz --model E2 \
    --depths 5 10 15 20 30 40 --max-per-class 300 --seed 0 --workers 4 \
    --json-out results/coverage_sweep_chr20.json
```

Repeat with `--loci data/loci.chr1.npz` / `data/loci.chrX.npz` for the other
chromosomes, or pass multiple `--loci` files to pool them.

## 6. Reproduce every number in ANALYSIS.md

```
python scripts/analysis_checks.py --results results --loci data/loci.chr20.npz
```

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
| Coverage sweep depths | 5, 10, 15, 20, 30, 40x |
| Chromosomes | chr20 (primary), chr1, chrX |
| Primary confirmatory model | E2 (homopolymer-aware gap cost) |
