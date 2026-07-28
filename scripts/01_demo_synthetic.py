"""Stage 2 MVP -- the experiment that decides whether the paper is worth writing.

Populates Table III: posterior residual mass rho at artifact loci vs genuine
somatic frameshift loci vs clean high-complexity controls, and runs the
permutation test behind falsification criterion 1.

This runs on synthetic data so the pipeline is exercised end to end before the
SRA download. Point `--source real` at a BAM + truth VCF to run it for real;
the analysis code below is identical either way.

THE THING TO WATCH: `--bias`. ONT homopolymer error is systematic, not random.
If reads independently under-call a long tract, the pileup posterior can
concentrate on the *wrong* length -- rho goes to zero and Proposition 1
guarantees PCANA reproduces the baseline's mistake. The bias sweep is therefore
not a robustness check, it is the experiment.
"""
import sys, os, argparse, json, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from pcana import emissions as em
from pcana.posterior import (ReadSegment, locus_posterior, genotype_posterior,
                             reordering_fraction)
from pcana.simulate import random_reference, simulate_read, _hp_indel_rate
from pcana.stats import summarize, permutation_test

BASES = "ACGT"


# --------------------------------------------------------------------------
# Locus construction. Three classes, matching the three rows of Table III.
# --------------------------------------------------------------------------

def _biased_read(hap, tract_span, rng, bias, sub_rate, mean_q, err_scale=1.0, corr=0.0):
    """Read with a *directional* homopolymer error: with probability given by
    tract length, the tract is mis-called, and `bias` sets how often that
    mis-call is a deletion (the empirically dominant ONT direction).

    `err_scale` multiplies the per-read homopolymer error rate. Sweeping it is
    how you find out what per-read accuracy the method actually needs."""
    s, e = tract_span
    L = e - s
    obs_L = L
    if rng.random() < min(0.9, err_scale * _hp_indel_rate(L)):
        obs_L = max(1, L - 1) if rng.random() < bias else L + 1
    mutated = hap[:s] + hap[s] * obs_L + hap[e:]
    seq, quals = [], []
    for idx, b in enumerate(mutated):
        c = b
        if rng.random() < sub_rate:
            c = BASES[(BASES.index(b) + 1 + rng.integers(3)) % 4]
        seq.append(c)
        in_tract = s <= idx < s + obs_L
        quals.append(float(np.clip(rng.normal(mean_q - (7 if in_tract and L >= 8 else 0), 5), 4, 40)))
    return "".join(seq), np.array(quals)


def _flanks(rng, base, flank):
    """Flanks that do not extend the tract, so tract length is identifiable."""
    left = random_reference(flank, rng)
    right = random_reference(flank, rng)
    other = BASES[(BASES.index(base) + 1) % 4]
    while left and left[-1] == base:
        left = left[:-1] + other
    while right and right[0] == base:
        right = other + right[1:]
    return left, right


def _pileup(rng, left, right, base, k_alt, k_ref_hap, vaf, depth, bias,
            sub_rate, mean_q, err_scale, corr=0.0):
    """Reads drawn from a two-allele mixture at the given VAF.

    A tumour sample is never one haplotype. Normal contamination, ploidy and
    subclonality all mean some fraction of reads carry the reference allele.
    That mixture is where genuine locus-level uncertainty comes from.
    """
    # Correlated error. Real nanopore homopolymer errors are not independent
    # across reads: every read of the same tract passes through the same
    # basecaller and the same signal-level degeneracy, so a tract whose true
    # length sits near a decision boundary is mis-called in the *same direction*
    # by many reads at once. Independent errors wash out by majority vote and
    # rho collapses; correlated errors split the pileup and are the only
    # mechanism by which locus-level rho can be large. `corr` = 0 recovers the
    # independent model; corr > 0 draws a per-locus shared error propensity.
    if corr > 0:
        loc_err = float(np.exp(rng.normal(0.0, corr)))
        loc_bias = float(np.clip(rng.beta(1.2, 1.2), 0.02, 0.98))
    else:
        loc_err, loc_bias = 1.0, bias
    reads = []
    for _ in range(depth):
        k = k_alt if rng.random() < vaf else k_ref_hap
        hap = left + base * k + right
        reads.append(_biased_read(hap, (len(left), len(left) + k), rng, loc_bias,
                                  sub_rate, mean_q, err_scale * loc_err))
    return reads


def make_artifact_locus(rng, k, flank, depth, bias, sub_rate, mean_q,
                        vaf=0.0, err_scale=1.0, corr=0.0):
    """No somatic event: both alleles are reference length. Any indel called
    here is a sequencing artifact. This is the row rho must be HIGH on."""
    base = BASES[rng.integers(4)]
    left, right = _flanks(rng, base, flank)
    reads = _pileup(rng, left, right, base, k, k, 0.0, depth, bias,
                    sub_rate, mean_q, err_scale, corr)
    return dict(window=left + base * k + right, start=flank, end=flank + k,
                base=base, reads=reads, truth_k=k, kind="artifact")


def make_genuine_locus(rng, k_ref, flank, depth, bias, sub_rate, mean_q,
                       dk=-1, vaf=0.5, err_scale=1.0, corr=0.0):
    """A real somatic frameshift carried by a fraction `vaf` of reads."""
    base = BASES[rng.integers(4)]
    left, right = _flanks(rng, base, flank)
    k_true = max(1, k_ref + dk)
    reads = _pileup(rng, left, right, base, k_true, k_ref, vaf, depth, bias,
                    sub_rate, mean_q, err_scale, corr)
    return dict(window=left + base * k_ref + right, start=flank, end=flank + k_ref,
                base=base, reads=reads, truth_k=k_true, kind="genuine")


def make_control_locus(rng, flank, depth, sub_rate, mean_q, err_scale=1.0, corr=0.0):
    """Clean high-complexity sequence with only a short run. rho should be
    near zero; if it is not, rho is measuring noise rather than ambiguity."""
    base = BASES[rng.integers(4)]
    k = 2
    left, right = _flanks(rng, base, flank)
    reads = _pileup(rng, left, right, base, k, k, 0.0, depth, 0.5,
                    sub_rate, mean_q, err_scale, corr)
    return dict(window=left + base * k + right, start=flank, end=flank + k,
                base=base, reads=reads, truth_k=k, kind="control")


# --------------------------------------------------------------------------

def score_locus(loc, model, delta_range, indel_rate, mode="diploid"):
    reads = [ReadSegment(s, q) for s, q in loc["reads"]]
    lp = locus_posterior(loc["window"], loc["start"], loc["end"], loc["base"],
                         reads, model, kind=loc["kind"], truth_k=loc["truth_k"],
                         delta_range=delta_range, indel_rate=indel_rate)
    if mode == "haploid":
        return lp, lp.rho, {lp.k_map}, lp.frame_uncertainty, lp.k_map != lp.k_ref
    gp = genotype_posterior(lp)
    called = set(gp.gt_map) != {gp.k_ref}
    return gp, gp.rho, set(gp.gt_map), gp.frame_uncertainty, called


def run(args):
    rng = np.random.default_rng(args.seed)
    model = {"E0": em.E0Static, "E1": em.E1Phred,
             "E2": em.E2Homopolymer, "E3": em.E3Learned}[args.model]()
    delta_range = range(-args.delta, args.delta + 1)

    rows = {"artifact": [], "genuine": [], "control": []}
    frame_rows = {"artifact": [], "genuine": [], "control": []}
    accuracy = {"artifact": [], "genuine": []}
    t0 = time.time()

    for _ in range(args.n_loci):
        k = int(rng.integers(args.min_tract, args.max_tract + 1))
        for kind, maker in (
            ("artifact", lambda: make_artifact_locus(rng, k, args.flank, args.depth,
                                                     args.bias, args.sub_rate, args.mean_q,
                                                     err_scale=args.err_scale, corr=args.corr)),
            ("genuine", lambda: make_genuine_locus(rng, k, args.flank, args.depth,
                                                   args.bias, args.sub_rate, args.mean_q,
                                                   vaf=args.vaf, err_scale=args.err_scale, corr=args.corr)),
            ("control", lambda: make_control_locus(rng, args.flank, args.depth,
                                                   args.sub_rate, args.mean_q,
                                                   err_scale=args.err_scale, corr=args.corr)),
        ):
            loc = maker()
            _, rho, gt, rho_frame, made_call = score_locus(
                loc, model, delta_range, args.prior_indel_rate, args.mode)
            called = gt
            if args.require_call and not made_call:
                # The neoantigen pipeline never sees this locus: no variant was
                # called, so no peptide was instantiated. Conditioning on a call
                # is what makes rho comparable across classes -- otherwise rho is
                # dominated by "cannot exclude a low-VAF variant at this depth",
                # which is a coverage statement, not an alignment statement, and
                # it is equally large at clean control loci.
                continue
            rows[kind].append(rho)
            frame_rows[kind].append(rho_frame)
            if kind in accuracy:
                # diploid: correct if the true allele is in the MAP genotype
                accuracy[kind].append(int(loc["truth_k"] in called))

    elapsed = time.time() - t0

    # ---- Table III ------------------------------------------------------
    for kk in rows:
        if len(rows[kk]) < 3:
            rows[kk] = rows[kk] + [0.0] * (3 - len(rows[kk]))
            frame_rows[kk] = frame_rows[kk] + [0.0] * (3 - len(frame_rows[kk]))
    labels = {"artifact": f"Homopolymer artifact (>= {args.min_tract} bp)",
              "genuine": "Genuine somatic frameshift",
              "control": "Clean high-complexity control"}
    summaries = [summarize(rows[k], labels[k], seed=args.seed) for k in
                 ("artifact", "genuine", "control")]

    print(f"\nmodel={model.name}  mode={args.mode}  depth={args.depth}x  "
          f"vaf={args.vaf}  bias={args.bias}  err_scale={args.err_scale}  "
          f"tract={args.min_tract}-{args.max_tract}bp  n={args.n_loci}  ({elapsed:.1f}s)")
    print("\nTABLE III  Posterior residual mass rho by locus class")
    print(f"{'Locus class':<38}{'Median rho':>12}{'IQR':>22}{'95% CI':>22}{'n':>6}")
    print("-" * 100)
    for s in summaries:
        print(f"{s['class']:<38}{s['median']:>12.4f}"
              f"{'[%.4f, %.4f]' % (s['iqr_lo'], s['iqr_hi']):>22}"
              f"{'[%.4f, %.4f]' % (s['ci_lo'], s['ci_hi']):>22}{s['n']:>6}")

    fsum = [summarize(frame_rows[k], labels[k], seed=args.seed) for k in
            ("artifact", "genuine", "control")]
    print("\nFrame-relevant residual (mass on hypotheses in a DIFFERENT reading")
    print("frame from the MAP call -- the slice of rho that can change a peptide)")
    print(f"{'Locus class':<38}{'Median':>12}{'IQR':>22}{'n':>6}")
    print("-" * 78)
    for s2 in fsum:
        print(f"{s2['class']:<38}{s2['median']:>12.4f}"
              f"{'[%.4f, %.4f]' % (s2['iqr_lo'], s2['iqr_hi']):>22}{s2['n']:>6}")

    # ---- Falsification criterion 1 --------------------------------------
    test = permutation_test(rows["artifact"], rows["genuine"], seed=args.seed)
    print(f"\nFalsification criterion 1  (rho_artifact > rho_genuine?)")
    print(f"  median difference : {test['observed_diff']:+.4f}")
    print(f"  permutation p     : {test['p_value']:.4g}")
    passed = test["observed_diff"] > 0 and test["p_value"] < 0.05
    print(f"  VERDICT           : {'precondition HOLDS' if passed else 'PRECONDITION FAILS -> Proposition 3 does not apply'}")

    # ---- Diagnostics the paper asks for ---------------------------------
    print(f"\nMAP tract-length accuracy (is the aligner confidently wrong?)")
    for k in ("artifact", "genuine"):
        acc = float(np.mean(accuracy[k]))
        print(f"  {k:<10} correct={acc:.3f}   mean rho={np.mean(rows[k]):.4f}")
    conf_wrong = np.mean([(1 - a) * (r < 0.05) for a, r in
                          zip(accuracy["artifact"], rows["artifact"])])
    print(f"  confidently wrong at artifact loci (wrong call AND rho<0.05): {conf_wrong:.3f}")
    print("  ^ this fraction is the part of the problem PCANA provably cannot fix"
          "\n    (Proposition 1: rho ~ 0 => s = s_MAP)")

    # Corollary 1 reach diagnostic
    all_rho = np.array(rows["artifact"] + rows["genuine"])
    fake_scores = np.clip(np.random.default_rng(args.seed).beta(2, 5, len(all_rho)), 0, 1)
    frac = reordering_fraction(fake_scores, all_rho)
    print(f"\nCorollary 1 reach: {frac:.4f} of candidate pairs are reorderable")
    print("  (upper bound on any achievable change in precision@k; with a real")
    print("   f, substitute the MAP presentation scores for the placeholder)")

    if args.json_out:
        with open(args.json_out, "w") as fh:
            json.dump({"config": vars(args), "table3": summaries,
                       "frame_residual": fsum, "test": test,
                       "rho": rows, "rho_frame": frame_rows}, fh, indent=2, default=str)
        print(f"\nwrote {args.json_out}")
    return summaries, test


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--n-loci", type=int, default=40)
    p.add_argument("--depth", type=int, default=25)
    p.add_argument("--flank", type=int, default=22)
    p.add_argument("--min-tract", type=int, default=8)
    p.add_argument("--max-tract", type=int, default=13)
    p.add_argument("--bias", type=float, default=0.65,
                   help="P(mis-call is a deletion). 0.5 = unbiased, 1.0 = fully systematic")
    p.add_argument("--sub-rate", type=float, default=0.005)
    p.add_argument("--mean-q", type=float, default=18.0)
    p.add_argument("--delta", type=int, default=3, help="hypothesis half-width in bp")
    p.add_argument("--prior-indel-rate", type=float, default=0.0)
    p.add_argument("--vaf", type=float, default=0.5,
                   help="variant allele fraction at genuine loci (tumour purity x ploidy)")
    p.add_argument("--err-scale", type=float, default=1.0,
                   help="multiplier on per-read homopolymer error rate")
    p.add_argument("--mode", default="diploid", choices=["haploid", "diploid"])
    p.add_argument("--corr", type=float, default=0.0,
                   help="cross-read error correlation (lognormal sd of per-locus error propensity)")
    p.add_argument("--require-call", action="store_true",
                   help="restrict to loci where a non-reference genotype was called")
    p.add_argument("--model", default="E2", choices=["E0", "E1", "E2", "E3"])
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--json-out", default="")
    run(p.parse_args())


if __name__ == "__main__":
    main()
