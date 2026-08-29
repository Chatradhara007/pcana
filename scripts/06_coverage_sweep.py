"""Coverage-downsampling sweep -- one pre-specified primary model, run at
5/10/15/20/30/40x by subsampling the already-extracted read pileups.

This answers the coverage-titration question the original design could not:
the extracted BAM pileups top out at ~51-60x, so nothing below that was ever
observed (ANALYSIS.md F5). Downsampling from the captured pileup, rather than
re-extracting from the BAM, costs no new data and keeps every other variable
(locus set, hypothesis construction, model) fixed across coverage levels.

    python scripts/06_coverage_sweep.py --loci data/loci.chr20.npz --model E2 \
        --depths 5 10 15 20 30 40 --json-out results/coverage_sweep.json

Uses the same score() / stratified_class_effect() primary test as
04_analyze_loci.py, at a single pre-specified model (default E2 -- the
paper's homopolymer-aware error model) so the sweep is not itself a source of
post-hoc model shopping.
"""
import sys, os, argparse, json, time
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from importlib import import_module
analyze = import_module("04_analyze_loci")

from pcana import emissions as em
from pcana.stats import summarize, stratified_class_effect, negative_control_permutation

CLASSES = ("artifact", "genuine", "control")


def run_one_depth(loci, model, depth, max_per_class, min_depth, allele_prior,
                  vaf_grid, seed, workers=1):
    jobs = []
    for c in CLASSES:
        for i, loc in enumerate(loci[c][:max_per_class]):
            if len(loc["reads"]) < min_depth:
                continue
            jobs.append((c, i, loc, model, 3, "diploid", allele_prior,
                        vaf_grid, depth, seed + 1000 * len(jobs)))

    rho = {c: [] for c in CLASSES}
    per_locus = []
    if workers > 1:
        with ProcessPoolExecutor(max_workers=workers) as ex:
            results = list(ex.map(analyze._score_worker, jobs, chunksize=4))
    else:
        results = [analyze._score_worker(job) for job in jobs]
    for c, i, r in results:
        if r is None or r["depth"] < min(depth, min_depth):
            continue            # locus did not have enough captured reads for this depth
        rho[c].append(r["rho"])
        per_locus.append({"locus_class": c, **r})
    return rho, per_locus


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--loci", required=True, nargs="+",
                   help="one or more loci.npz files (e.g. chr1, chr20, chrX), pooled")
    p.add_argument("--model", default="E2", choices=["E0", "E1", "E2", "E3"])
    p.add_argument("--depths", type=int, nargs="+",
                   default=[5, 10, 15, 20, 30, 40])
    p.add_argument("--max-per-class", type=int, default=300)
    p.add_argument("--min-depth", type=int, default=5)
    p.add_argument("--allele-prior", type=float, default=0.02)
    p.add_argument("--vaf-grid", default="symmetric", choices=["symmetric", "legacy"])
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--json-out", default="results/coverage_sweep.json")
    a = p.parse_args()

    model = {"E0": em.E0Static, "E1": em.E1Phred,
             "E2": em.E2Homopolymer, "E3": em.E3Learned}[a.model]()
    vaf_grid = analyze.VAF_GRIDS[a.vaf_grid]

    loci = {c: [] for c in CLASSES}
    for path in a.loci:
        z = analyze.load(path)
        for c in CLASSES:
            loci[c].extend(z[c])
    print(f"pooled loci: " + "  ".join(f"{c}={len(loci[c])}" for c in CLASSES))

    results = {}
    t0 = time.time()
    for depth in a.depths:
        print(f"\n=== coverage {depth}x ===", flush=True)
        rho, per_locus = run_one_depth(loci, model, depth, a.max_per_class,
                                       a.min_depth, a.allele_prior, vaf_grid, a.seed,
                                       workers=a.workers)
        row = {"depth": depth, "n": {c: len(rho[c]) for c in CLASSES}}
        for c in CLASSES:
            if len(rho[c]) >= 3:
                row[f"median_rho_{c}"] = float(np.median(rho[c]))
        if len(rho["artifact"]) >= 8 and len(rho["genuine"]) >= 8:
            art = [r for r in per_locus if r["locus_class"] == "artifact"]
            gen = [r for r in per_locus if r["locus_class"] == "genuine"]
            y = [r["rho"] for r in art] + [r["rho"] for r in gen]
            is_art = [1.0] * len(art) + [0.0] * len(gen)
            tl = [r["tract_len"] for r in art] + [r["tract_len"] for r in gen]
            dp = [r["depth"] for r in art] + [r["depth"] for r in gen]
            row["primary_test"] = stratified_class_effect(y, is_art, tl, dp, seed=a.seed)
            row["negative_control"] = negative_control_permutation(
                y, is_art, tl, dp, n_perm=100, seed=a.seed)
        results[str(depth)] = row
        print(f"  n={row['n']}  " +
             "  ".join(f"median_rho_{c}={row.get('median_rho_'+c, float('nan')):.4f}"
                       for c in CLASSES if f"median_rho_{c}" in row))
        if "primary_test" in row:
            print(f"  primary class coef={row['primary_test']['class_coef']:+.4f}"
                 f"  p={row['primary_test']['p_value']:.4g}")

    print(f"\nCoverage summary (primary model {a.model})")
    print(f"{'depth':>6}{'rho_artifact':>15}{'rho_genuine':>15}{'class_coef':>13}{'p':>10}")
    for depth in a.depths:
        row = results[str(depth)]
        pt = row.get("primary_test", {})
        print(f"{depth:>6}{row.get('median_rho_artifact', float('nan')):>15.4f}"
              f"{row.get('median_rho_genuine', float('nan')):>15.4f}"
              f"{pt.get('class_coef', float('nan')):>13.4f}"
              f"{pt.get('p_value', float('nan')):>10.4g}")

    os.makedirs(os.path.dirname(a.json_out) or ".", exist_ok=True)
    json.dump({"config": vars(a), "sweep": results},
              open(a.json_out, "w"), indent=2, default=str)
    print(f"\nwrote {a.json_out}   ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
