#!/usr/bin/env bash
# Everything that runs without downloading anything. ~4 minutes.
# Use this to confirm a fresh clone works before you touch real data.
set -euo pipefail
cd "$(dirname "$0")"

echo "=== Step 0: correctness checks ==="
python scripts/00_validate.py

echo
echo "=== Step 1: Table III on synthetic data ==="
python scripts/01_demo_synthetic.py --n-loci 20 --depth 20 --vaf 0.35 \
    --require-call --json-out results/demo_table3.json

echo
echo "=== Step 2: regime sweep ==="
python scripts/02_regime_sweep.py --n-loci 6 --json-out results/regime.json

echo
echo "=== Step 6: prior sensitivity sweep (needs real loci) ==="
if [ -f loci.npz ]; then
    python scripts/06_prior_sweep.py --loci loci.npz \
        --json-out results/prior_sweep.json
else
    echo "  skipped: loci.npz not present -- run scripts/03_extract_loci.py first."
fi

echo
echo "=== Step 7: fit E2's error table (needs a held-out BAM) ==="
if [ -n "${PCANA_REF:-}" ] && [ -n "${PCANA_BAM:-}" ]; then
    python scripts/07_fit_e2.py --ref "$PCANA_REF" --bam "$PCANA_BAM" \
        --chroms ${PCANA_FIT_CHROMS:-chr21 chr22} \
        --json-out results/e2_table.json
else
    echo "  skipped: set PCANA_REF and PCANA_BAM to fit E2 on held-out"
    echo "  chromosomes. Until then E2 uses its hand-set exponential."
fi

echo
echo "=== Step 8: locus-construction invariant (P0-1, ANALYSIS.md F2) ==="
python scripts/check_locus_invariant.py \
    --json-out results/control_invariant.json

echo
echo "Done. Steps 3-5 need real data -- see GUIDE.md."
