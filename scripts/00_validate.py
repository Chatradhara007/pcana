"""Implementation correctness checks. Run this before touching real data.

Each check corresponds to something the paper asserts. If a check fails, the
corresponding claim in the paper is not being tested by the code -- it is being
assumed by it.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from pcana import emissions as em
from pcana.pairhmm import forward_loglik
from pcana.posterior import ReadSegment, locus_posterior, proposition1_gap
from pcana.simulate import make_locus, random_reference

RNG = np.random.default_rng(7)
OK, FAIL = "PASS", "FAIL"


def check(name, cond, detail=""):
    print(f"  [{OK if cond else FAIL}] {name}" + (f"  -- {detail}" if detail else ""))
    return bool(cond)


def c1_forward_is_a_probability():
    """Sum of P(read | ref) over all reads of a fixed length must be <= 1.
    Catches transition-normalisation bugs, which silently bias every downstream
    hypothesis comparison."""
    print("\nC1. Forward likelihood is sub-normalised over reads")
    ref = "ACGTACGTAC"
    model = em.E0Static()
    tot = 0.0
    L = 6
    from itertools import product
    for tup in product("ACGT", repeat=L):
        read = "".join(tup)
        q = np.full(L, 20.0)
        tot += np.exp(forward_loglik(ref, read, q, model))
    return check("sum_reads P(read|ref) <= 1", tot <= 1.0 + 1e-6, f"sum={tot:.4f}")


def c2_posterior_recovers_truth():
    """With error-free reads the posterior must concentrate on the true tract
    length. If it does not, the likelihood has a length bias and every rho is
    contaminated."""
    print("\nC2. Posterior recovers k_true from clean reads")
    ok = True
    for k_true in (8, 10, 12):
        loc = make_locus(RNG, k_true, depth=15, sub_rate=0.0, mean_q=35.0)
        # error-free reads == the haplotype itself
        reads = [ReadSegment(loc["hap"], np.full(len(loc["hap"]), 35.0))
                 for _ in range(10)]
        window = loc["left"] + loc["base"] * k_true + loc["right"]
        lp = locus_posterior(window, len(loc["left"]), len(loc["left"]) + k_true,
                             loc["base"], reads, em.E2Homopolymer())
        ok &= check(f"k_true={k_true} recovered", lp.k_map == k_true,
                    f"k_MAP={lp.k_map}, rho={lp.rho:.4f}")
    return ok


def c3_rho_to_zero_under_certainty():
    """Proposition 1 is a limit statement. rho must fall toward 0 as evidence
    accumulates; otherwise the 'reduces to standard pipeline' safety property
    is not actually realised by this estimator."""
    print("\nC3. rho decreases with coverage (Proposition 1 limit)")
    k_true = 9
    loc = make_locus(RNG, k_true, depth=60, sub_rate=0.002, mean_q=28.0)
    window = loc["left"] + loc["base"] * k_true + loc["right"]
    rhos = []
    for depth in (2, 5, 10, 20, 40):
        reads = [ReadSegment(s, q) for s, q in loc["reads"][:depth]]
        lp = locus_posterior(window, len(loc["left"]), len(loc["left"]) + k_true,
                             loc["base"], reads, em.E2Homopolymer())
        rhos.append(lp.rho)
        print(f"      depth={depth:3d}  rho={lp.rho:.4f}  k_MAP={lp.k_map}")
    return check("rho(40x) < rho(2x)", rhos[-1] < rhos[0],
                 f"{rhos[0]:.4f} -> {rhos[-1]:.4f}")


def c4_proposition1_bound():
    """|s - s_MAP| <= rho, checked numerically against an arbitrary f in [0,1]."""
    print("\nC4. Proposition 1 bound |s - s_MAP| <= rho")
    loc = make_locus(RNG, 11, depth=12, mean_q=18.0)
    window = loc["left"] + loc["base"] * 11 + loc["right"]
    reads = [ReadSegment(s, q) for s, q in loc["reads"]]
    lp = locus_posterior(window, len(loc["left"]), len(loc["left"]) + 11,
                         loc["base"], reads, em.E2Homopolymer())
    ok = True
    for trial in range(20):
        vals = {int(k): float(RNG.random()) for k in lp.ks}
        r = proposition1_gap(lp, lambda k: vals[int(k)])
        ok &= r["bound_holds"]
    return check("bound holds over 20 random f", ok,
                 f"rho={lp.rho:.4f}")


def c5_flat_prior_does_not_forge_certainty():
    """Under a flat prior with zero reads the posterior must be uniform and rho
    maximal. A rho that is low with no evidence means the prior is doing the
    work, not the data."""
    print("\nC5. No evidence => no certainty")
    window = random_reference(30, RNG) + "A" * 10 + random_reference(30, RNG)
    lp = locus_posterior(window, 30, 40, "A", [], em.E2Homopolymer(), indel_rate=0.0)
    expected = 1.0 - 1.0 / len(lp.ks)
    return check("rho == 1 - 1/|K| with no reads", abs(lp.rho - expected) < 1e-6,
                 f"rho={lp.rho:.4f}, expected={expected:.4f}")


def c6_emission_models_are_interchangeable():
    """The A1/A2/A3 ablation requires that swapping E-models changes only the
    error model, not the interface."""
    print("\nC6. E0/E1/E2/E3 all run through the same call path")
    loc = make_locus(RNG, 10, depth=8, mean_q=16.0)
    window = loc["left"] + loc["base"] * 10 + loc["right"]
    reads = [ReadSegment(s, q) for s, q in loc["reads"]]
    ok = True
    for name, model in [("E0", em.E0Static()), ("E1", em.E1Phred()),
                        ("E2", em.E2Homopolymer()), ("E3", em.E3Learned())]:
        lp = locus_posterior(window, len(loc["left"]), len(loc["left"]) + 10,
                             loc["base"], reads, model)
        print(f"      {name}: k_MAP={lp.k_map}  rho={lp.rho:.4f}")
        ok &= np.isfinite(lp.rho)
    return check("all four models produce finite rho", ok)


if __name__ == "__main__":
    results = [c1_forward_is_a_probability(), c2_posterior_recovers_truth(),
               c3_rho_to_zero_under_certainty(), c4_proposition1_bound(),
               c5_flat_prior_does_not_forge_certainty(),
               c6_emission_models_are_interchangeable()]
    print("\n" + "=" * 62)
    print(f"{sum(results)}/{len(results)} checks passed")
    sys.exit(0 if all(results) else 1)
