"""Run Table III on real extracted loci.

This closes the loop: extract_loci.py writes loci.npz from a BAM + truth VCF,
and this script turns it into Table III with confidence intervals and the
falsification-criterion-1 verdict. Identical analysis code to the synthetic
path, so the two are directly comparable.

    python scripts/extract_loci.py --ref ... --bam ... --truth-vcf ... \
        --mask-bed ... --chroms chr20 --out loci.npz
    python scripts/analyze_loci.py --loci loci.npz --model E2 --require-call
"""
import sys, os, argparse, json, time
from concurrent.futures import ProcessPoolExecutor
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from pcana import emissions as em
from pcana.posterior import (ReadSegment, locus_posterior, genotype_posterior,
                             reordering_fraction, SYMMETRIC_VAF_GRID,
                             LEGACY_VAF_GRID)
from pcana.stats import (summarize, permutation_test, stratified_class_effect,
                         negative_control_permutation)

CLASSES = ("artifact", "genuine", "control")
VAF_GRIDS = {"symmetric": SYMMETRIC_VAF_GRID, "legacy": LEGACY_VAF_GRID}


def load(path):
    z = np.load(path, allow_pickle=True)
    return {c: list(z[c]) if c in z else [] for c in CLASSES}


def downsample_reads(reads, target_depth, rng):
    """Subsample a read pileup without replacement to `target_depth`, or
    leave it unchanged if it is already at or below that depth."""
    if target_depth is None or len(reads) <= target_depth:
        return reads
    idx = rng.choice(len(reads), size=target_depth, replace=False)
    return [reads[i] for i in sorted(idx)]


def score(loc, model, delta, mode, allele_prior, vaf_grid=None,
         downsample=None, rng=None):
    reads = [ReadSegment(s, np.asarray(q, float)) for s, q in loc["reads"]]
    if downsample is not None:
        reads = downsample_reads(reads, downsample, rng)
    if not reads:
        return None
    lp = locus_posterior(loc["window"], loc["start"], loc["end"], loc["base"],
                         reads, model, delta_range=range(-delta, delta + 1),
                         kind=loc["kind"], truth_k=loc.get("truth_k"))
    base = loc.get("base", "")
    at_gc = "AT" if base in ("A", "T") else ("GC" if base in ("G", "C") else "other")
    if mode == "haploid":
        return dict(rho=lp.rho, rho_frame=lp.frame_uncertainty,
                    called=lp.k_map != lp.k_ref, depth=len(reads),
                    tract_len=lp.k_ref, key=loc.get("key", ""), base=base,
                    at_gc=at_gc, chrom=loc.get("chrom", ""))
    gp = genotype_posterior(lp, vaf_grid=vaf_grid, allele_prior=allele_prior)
    return dict(rho=gp.rho, rho_frame=gp.frame_uncertainty,
                called=set(gp.gt_map) != {gp.k_ref}, depth=len(reads),
                tract_len=lp.k_ref, key=loc.get("key", ""), base=base,
                at_gc=at_gc, chrom=loc.get("chrom", ""))


def _score_worker(args):
    """Picklable top-level wrapper so score() can run under
    ProcessPoolExecutor: locus_posterior's n_reads x n_hypotheses forward
    passes are independent per locus with no shared state, a ~10-line
    change for a multi-core speedup (ANALYSIS.md P3.12)."""
    c, i, loc, model, delta, mode, allele_prior, vaf_grid, downsample, seed = args
    rng = np.random.default_rng(seed) if downsample is not None else None
    r = score(loc, model, delta, mode, allele_prior, vaf_grid=vaf_grid,
             downsample=downsample, rng=rng)
    return c, i, r


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--loci", required=True, help="loci.npz from extract_loci.py")
    p.add_argument("--model", default="E2", choices=["E0", "E1", "E2", "E3"])
    p.add_argument("--mode", default="diploid", choices=["haploid", "diploid"])
    p.add_argument("--delta", type=int, default=3)
    p.add_argument("--allele-prior", type=float, default=0.02)
    p.add_argument("--vaf-grid", default="symmetric", choices=["symmetric", "legacy"],
                   help="'legacy' reproduces the pre-fix asymmetric grid for comparison only")
    p.add_argument("--downsample", type=int, default=None,
                   help="subsample each locus's read pileup to this depth before scoring")
    p.add_argument("--require-call", action="store_true")
    p.add_argument("--max-per-class", type=int, default=300)
    p.add_argument("--min-depth", type=int, default=8)
    p.add_argument("--json-out", default="table3.json")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--workers", type=int, default=1,
                   help="parallel worker processes; loci are independent so this scales linearly")
    a = p.parse_args()

    model = {"E0": em.E0Static, "E1": em.E1Phred,
             "E2": em.E2Homopolymer, "E3": em.E3Learned}[a.model]()
    vaf_grid = VAF_GRIDS[a.vaf_grid] if a.mode == "diploid" else None
    loci = load(a.loci)
    rho = {c: [] for c in CLASSES}
    rho_f = {c: [] for c in CLASSES}
    ncalled = {c: 0 for c in CLASSES}
    depths = {c: [] for c in CLASSES}
    per_locus_by_key = {}      # full records, so figures can be regenerated without rerunning

    jobs = []
    for c in CLASSES:
        for i, loc in enumerate(loci[c][: a.max_per_class]):
            if len(loc["reads"]) < a.min_depth:
                continue
            jobs.append((c, i, loc, model, a.delta, a.mode, a.allele_prior,
                        vaf_grid, a.downsample, a.seed + 1000 * len(jobs)))

    t0 = time.time()
    n_done = 0
    if a.workers > 1:
        with ProcessPoolExecutor(max_workers=a.workers) as ex:
            for c, i, r in ex.map(_score_worker, jobs, chunksize=4):
                n_done += 1
                if r is None:
                    continue
                ncalled[c] += int(r["called"])
                depths[c].append(r["depth"])
                if a.require_call and not r["called"]:
                    continue
                rho[c].append(r["rho"])
                rho_f[c].append(r["rho_frame"])
                per_locus_by_key[(c, i)] = {"locus_class": c, **r}
                if n_done % 25 == 0:
                    print(f"  {n_done}/{len(jobs)} loci ({time.time()-t0:.0f}s)", flush=True)
    else:
        for job in jobs:
            c, i, r = _score_worker(job)
            n_done += 1
            if r is None:
                continue
            ncalled[c] += int(r["called"])
            depths[c].append(r["depth"])
            if a.require_call and not r["called"]:
                continue
            rho[c].append(r["rho"])
            rho_f[c].append(r["rho_frame"])
            per_locus_by_key[(c, i)] = {"locus_class": c, **r}
            if n_done % 25 == 0:
                print(f"  {n_done}/{len(jobs)} loci ({time.time()-t0:.0f}s)", flush=True)

    per_locus = [per_locus_by_key[k] for k in sorted(per_locus_by_key)]

    labels = {"artifact": "Homopolymer artifact (>= 8 bp)",
              "genuine": "Genuine frameshift indel",
              "control": "Clean high-complexity control"}
    print(f"\nmodel={model.name}  mode={a.mode}  require_call={a.require_call}")
    print("\nTABLE III  Posterior residual mass rho by locus class")
    print(f"{'Locus class':<34}{'Median rho':>12}{'IQR':>22}{'95% CI':>22}{'n':>6}{'med depth':>11}")
    print("-" * 107)
    summaries = []
    for c in CLASSES:
        if len(rho[c]) < 3:
            print(f"{labels[c]:<34}{'insufficient loci':>12}{'':>44}{len(rho[c]):>6}")
            continue
        s = summarize(rho[c], labels[c], seed=a.seed)
        summaries.append(s)
        md = int(np.median(depths[c])) if depths[c] else 0
        print(f"{labels[c]:<34}{s['median']:>12.4f}"
              f"{'[%.4f, %.4f]' % (s['iqr_lo'], s['iqr_hi']):>22}"
              f"{'[%.4f, %.4f]' % (s['ci_lo'], s['ci_hi']):>22}{s['n']:>6}{md:>11}")

    print(f"\nCall rates (before --require-call filtering)")
    for c in CLASSES:
        tot = len(loci[c][: a.max_per_class])
        print(f"  {labels[c]:<34} {ncalled[c]}/{tot} loci produced a non-reference call")

    # A/T vs G/C breakdown -- long homopolymers in the human genome are
    # overwhelmingly A/T, so an unsplit result speaks mostly to poly-A/T
    # tracts. Report both separately rather than letting the pooled number
    # imply coverage of all four bases (ANALYSIS.md F7).
    print(f"\nA/T vs G/C breakdown (homopolymer classes)")
    at_gc_recs = {c: [r for r in per_locus if r["locus_class"] == c] for c in ("artifact", "genuine")}
    for c in ("artifact", "genuine"):
        for grp in ("AT", "GC"):
            vals = [r["rho"] for r in at_gc_recs[c] if r["at_gc"] == grp]
            if len(vals) >= 3:
                print(f"  {labels[c]:<34} {grp}  n={len(vals):<5} median rho={np.median(vals):.4f}")
            else:
                print(f"  {labels[c]:<34} {grp}  n={len(vals):<5} (insufficient)")

    primary = None
    negctrl = None
    unmatched = None
    if len(rho["artifact"]) >= 8 and len(rho["genuine"]) >= 8:
        art = [r for r in per_locus if r["locus_class"] == "artifact"]
        gen = [r for r in per_locus if r["locus_class"] == "genuine"]
        y = [r["rho"] for r in art] + [r["rho"] for r in gen]
        is_art = [1.0] * len(art) + [0.0] * len(gen)
        tl = [r["tract_len"] for r in art] + [r["tract_len"] for r in gen]
        dp = [r["depth"] for r in art] + [r["depth"] for r in gen]

        # PRIMARY, pre-specified confirmatory test: one OLS fit of
        # rho ~ class + tract_length + depth, significance from permuting
        # the class label only. Replaces the exploratory "distribution of
        # 60 random 1:1 matching draws" used during development (see
        # ANALYSIS.md F1), which is itself a form of post-hoc multiple
        # testing and must not be the number reported in the paper.
        primary = stratified_class_effect(y, is_art, tl, dp, seed=a.seed)
        holds = primary["class_coef"] > 0 and primary["p_value"] < 0.05
        print(f"\nPrimary confirmatory test (pre-specified): rho ~ class + tract_len + depth")
        print(f"  class coefficient (artifact - genuine, at matched tract_len/depth): {primary['class_coef']:+.4f}")
        print(f"  permutation p (class label permuted, {primary.get('n', 'n/a')} loci): {primary['p_value']:.4g}")
        print(f"  VERDICT: {'PRECONDITION HOLDS -- build Stage 3' if holds else 'PRECONDITION FAILS -- Proposition 3 does not apply'}")
        if holds:
            allr = np.array(y)
            print(f"\n  Stratified class effect is {primary['class_coef']:.4f}. By Proposition 2,")
            print(f"  marginalisation can only reorder candidate pairs whose presentation")
            print(f"  scores differ by less than the sum of their residual masses -- so a")
            print(f"  typical reorderable gap is ~{2*primary['class_coef']:.4f} plus the shared")
            print(f"  baseline of ~{2*np.median(allr):.3f}. Ask whether that is large relative")
            print(f"  to real BigMHC score spreads before committing to Stage 3.")

        # Negative control: this must fail. Random relabelling should show
        # no effect; if it does, the design (not the biology) is broken.
        negctrl = negative_control_permutation(y, is_art, tl, dp, seed=a.seed)
        print(f"\nNegative control (appendix diagnostic): {negctrl['n_draws']} random relabellings")
        print(f"  fraction reaching p<0.05 by chance: {negctrl['fraction_significant']:.3f}"
             f" (expect ~0.05)")
        print(f"  mean class coefficient under random labels: {negctrl['mean_coef']:+.5f} (expect ~0)")

        # Raw, unmatched median-difference test -- kept only as an appendix
        # diagnostic to show the confound the primary test corrects for. Not
        # the number that should be reported as the headline result.
        unmatched = permutation_test(rho["artifact"], rho["genuine"], seed=a.seed)
        print(f"\nAppendix diagnostic: raw unmatched median rho difference (confounded by tract length)")
        print(f"  observed diff: {unmatched['observed_diff']:+.4f}   permutation p: {unmatched['p_value']:.4g}")

    json.dump({"config": vars(a), "table3": summaries,
               "rho": rho, "rho_frame": rho_f, "call_counts": ncalled,
               "per_locus": per_locus, "primary_test": primary,
               "negative_control": negctrl,
               "appendix_unmatched_test": unmatched},
              open(a.json_out, "w"), indent=2, default=str)
    print(f"\nwrote {a.json_out}   ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
