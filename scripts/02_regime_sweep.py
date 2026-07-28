"""Map the region of (coverage, VAF, per-read error) where PCANA can act at all.

Motivation. A single run of rho_experiment.py returns one number and invites
you to believe it. But the interesting output is not "rho = 0.7" or "rho = 0.0";
it is the *boundary*. Proposition 1 says PCANA equals the baseline wherever
rho ~ 0. So before building anything downstream, find out where rho is not
zero, and then ask whether that region contains real clinical samples.

Two outcomes, both publishable:
  - The region is broad and includes 30x / VAF 0.3 tumour data. Build Stage 3.
  - The region is confined to low coverage and low VAF. Then the honest paper
    is "alignment-posterior propagation matters only for subclonal variants in
    long homopolymers", which is a narrower and more defensible claim than the
    current draft makes -- and Limitation 1 should be promoted to the abstract.
"""
import sys, os, argparse, json, itertools, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from pcana import emissions as em
from pcana.posterior import ReadSegment, locus_posterior, genotype_posterior
from pcana.stats import permutation_test
import importlib.util as _ilu
_spec = _ilu.spec_from_file_location(
    "demo_synthetic", os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                   "01_demo_synthetic.py"))
_demo = _ilu.module_from_spec(_spec); _spec.loader.exec_module(_demo)
make_artifact_locus = _demo.make_artifact_locus
make_genuine_locus = _demo.make_genuine_locus


def eval_cell(rng, model, depth, vaf, err_scale, n_loci, flank, min_t, max_t,
              bias, sub_rate, mean_q, delta, allele_prior, corr=0.0):
    rho_a, rho_g, called_a, called_g = [], [], [], []
    for _ in range(n_loci):
        k = int(rng.integers(min_t, max_t + 1))
        for kind in ("artifact", "genuine"):
            if kind == "artifact":
                loc = make_artifact_locus(rng, k, flank, depth, bias, sub_rate,
                                          mean_q, err_scale=err_scale, corr=corr)
            else:
                loc = make_genuine_locus(rng, k, flank, depth, bias, sub_rate,
                                         mean_q, vaf=vaf, err_scale=err_scale, corr=corr)
            reads = [ReadSegment(s, q) for s, q in loc["reads"]]
            lp = locus_posterior(loc["window"], loc["start"], loc["end"],
                                 loc["base"], reads, model,
                                 delta_range=range(-delta, delta + 1))
            gp = genotype_posterior(lp, allele_prior=allele_prior)
            made_call = set(gp.gt_map) != {gp.k_ref}
            if kind == "artifact":
                rho_a.append(gp.rho); called_a.append(int(made_call))
            else:
                rho_g.append(gp.rho); called_g.append(int(made_call))
    med = lambda x: float(np.median(x)) if len(x) else float("nan")
    test = permutation_test(rho_a, rho_g, n_perm=2000) if rho_a and rho_g else {"p_value": 1.0, "observed_diff": 0.0}
    return {"depth": depth, "vaf": vaf, "err_scale": err_scale,
            "rho_artifact": med(rho_a), "rho_genuine": med(rho_g),
            "fpr_artifact": float(np.mean(called_a)),
            "sens_genuine": float(np.mean(called_g)),
            "diff": test["observed_diff"], "p": test["p_value"]}


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--depths", type=int, nargs="+", default=[8, 15, 30])
    p.add_argument("--vafs", type=float, nargs="+", default=[0.15, 0.35, 0.70])
    p.add_argument("--err-scales", type=float, nargs="+", default=[1.0, 3.0])
    p.add_argument("--n-loci", type=int, default=8)
    p.add_argument("--flank", type=int, default=20)
    p.add_argument("--min-tract", type=int, default=9)
    p.add_argument("--max-tract", type=int, default=13)
    p.add_argument("--bias", type=float, default=0.65)
    p.add_argument("--sub-rate", type=float, default=0.005)
    p.add_argument("--mean-q", type=float, default=18.0)
    p.add_argument("--delta", type=int, default=2)
    p.add_argument("--allele-prior", type=float, default=0.02)
    p.add_argument("--corr", type=float, default=0.0,
                   help="cross-read error correlation; THE parameter that decides this method")
    p.add_argument("--model", default="E2")
    p.add_argument("--seed", type=int, default=3)
    p.add_argument("--json-out", default="")
    a = p.parse_args()

    model = {"E0": em.E0Static, "E1": em.E1Phred,
             "E2": em.E2Homopolymer, "E3": em.E3Learned}[a.model]()
    rng = np.random.default_rng(a.seed)

    print(f"\nREGIME SWEEP   model={model.name}  allele_prior={a.allele_prior}  "
          f"corr={a.corr}  n_loci/cell={a.n_loci}")
    print(f"{'depth':>6}{'VAF':>7}{'errx':>6}{'rho_artifact':>14}{'rho_genuine':>13}"
          f"{'FPR':>7}{'sens':>7}{'p':>9}  verdict")
    print("-" * 92)
    out = []
    t0 = time.time()
    for depth, vaf, es in itertools.product(a.depths, a.vafs, a.err_scales):
        r = eval_cell(rng, model, depth, vaf, es, a.n_loci, a.flank,
                      a.min_tract, a.max_tract, a.bias, a.sub_rate, a.mean_q,
                      a.delta, a.allele_prior, a.corr)
        out.append(r)
        actionable = (r["rho_artifact"] > 0.05) and (r["diff"] > 0) and (r["p"] < 0.05)
        print(f"{depth:>6}{vaf:>7.2f}{es:>6.1f}{r['rho_artifact']:>14.4f}"
              f"{r['rho_genuine']:>13.4f}{r['fpr_artifact']:>7.2f}"
              f"{r['sens_genuine']:>7.2f}{r['p']:>9.4f}  "
              f"{'ACTIONABLE' if actionable else '-'}")
    print("-" * 92)
    n_act = sum((r["rho_artifact"] > 0.05) and (r["diff"] > 0) and (r["p"] < 0.05) for r in out)
    print(f"{n_act}/{len(out)} cells actionable   ({time.time()-t0:.0f}s)")
    print("\nFPR  = fraction of artifact loci that produced a spurious non-ref call")
    print("sens = fraction of genuine loci detected")
    print("A cell is ACTIONABLE if artifact loci carry residual mass PCANA could")
    print("act on. Cells that are not actionable are cells where Proposition 1")
    print("guarantees PCANA returns exactly the baseline answer.")
    if a.json_out:
        json.dump({"config": vars(a), "cells": out}, open(a.json_out, "w"), indent=2)
        print(f"\nwrote {a.json_out}")


if __name__ == "__main__":
    main()
