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
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from pcana import emissions as em
from pcana.posterior import (ReadSegment, locus_posterior, genotype_posterior,
                             reordering_fraction)
from pcana.stats import summarize, permutation_test

CLASSES = ("artifact", "genuine", "control")


def load(path):
    z = np.load(path, allow_pickle=True)
    return {c: list(z[c]) if c in z else [] for c in CLASSES}


def score(loc, model, delta, mode, allele_prior):
    reads = [ReadSegment(s, np.asarray(q, float)) for s, q in loc["reads"]]
    if not reads:
        return None
    lp = locus_posterior(loc["window"], loc["start"], loc["end"], loc["base"],
                         reads, model, delta_range=range(-delta, delta + 1),
                         kind=loc["kind"], truth_k=loc.get("truth_k"))
    if mode == "haploid":
        return dict(rho=lp.rho, rho_frame=lp.frame_uncertainty,
                    called=lp.k_map != lp.k_ref, depth=len(reads),
                    tract_len=lp.k_ref, key=loc.get("key", ""))
    gp = genotype_posterior(lp, allele_prior=allele_prior)
    return dict(rho=gp.rho, rho_frame=gp.frame_uncertainty,
                called=set(gp.gt_map) != {gp.k_ref}, depth=len(reads),
                tract_len=lp.k_ref, key=loc.get("key", ""))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--loci", required=True, help="loci.npz from extract_loci.py")
    p.add_argument("--model", default="E2", choices=["E0", "E1", "E2", "E3"])
    p.add_argument("--mode", default="diploid", choices=["haploid", "diploid"])
    p.add_argument("--delta", type=int, default=3)
    p.add_argument("--allele-prior", type=float, default=0.02)
    p.add_argument("--require-call", action="store_true")
    p.add_argument("--max-per-class", type=int, default=300)
    p.add_argument("--min-depth", type=int, default=8)
    p.add_argument("--json-out", default="table3.json")
    p.add_argument("--seed", type=int, default=1)
    a = p.parse_args()

    model = {"E0": em.E0Static, "E1": em.E1Phred,
             "E2": em.E2Homopolymer, "E3": em.E3Learned}[a.model]()
    loci = load(a.loci)
    rho = {c: [] for c in CLASSES}
    rho_f = {c: [] for c in CLASSES}
    ncalled = {c: 0 for c in CLASSES}
    depths = {c: [] for c in CLASSES}
    per_locus = []      # full records, so figures can be regenerated without rerunning

    t0 = time.time()
    for c in CLASSES:
        for i, loc in enumerate(loci[c][: a.max_per_class]):
            if len(loc["reads"]) < a.min_depth:
                continue
            r = score(loc, model, a.delta, a.mode, a.allele_prior)
            if r is None:
                continue
            ncalled[c] += int(r["called"])
            depths[c].append(r["depth"])
            if a.require_call and not r["called"]:
                continue
            rho[c].append(r["rho"])
            rho_f[c].append(r["rho_frame"])
            per_locus.append({"locus_class": c, **r})
            if (i + 1) % 25 == 0:
                print(f"  {c}: {i+1} loci ({time.time()-t0:.0f}s)", flush=True)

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

    if len(rho["artifact"]) >= 3 and len(rho["genuine"]) >= 3:
        t = permutation_test(rho["artifact"], rho["genuine"], seed=a.seed)
        holds = t["observed_diff"] > 0 and t["p_value"] < 0.05
        print(f"\nFalsification criterion 1")
        print(f"  median rho difference (artifact - genuine): {t['observed_diff']:+.4f}")
        print(f"  permutation p: {t['p_value']:.4g}")
        print(f"  VERDICT: {'PRECONDITION HOLDS -- build Stage 3' if holds else 'PRECONDITION FAILS -- Proposition 3 does not apply'}")
        if holds:
            allr = np.array(rho["artifact"] + rho["genuine"])
            print(f"\n  Median rho at artifacts is {np.median(rho['artifact']):.3f}. By")
            print(f"  Proposition 2, marginalisation can only reorder candidate pairs")
            print(f"  whose presentation scores differ by less than the sum of their")
            print(f"  residual masses -- so a typical reorderable gap is ~{2*np.median(allr):.3f}.")
            print(f"  Ask whether that is large relative to real BigMHC score spreads")
            print(f"  before committing to Stage 3.")

    json.dump({"config": vars(a), "table3": summaries,
               "rho": rho, "rho_frame": rho_f, "call_counts": ncalled,
               "per_locus": per_locus},
              open(a.json_out, "w"), indent=2, default=str)
    print(f"\nwrote {a.json_out}   ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
