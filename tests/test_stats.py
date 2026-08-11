"""BCa tie correction and one-sided permutation tests (pcana/stats.py).

Sec. VI-C: "No result reported without an interval." These tests pin down the
two places where the interval and the p-value were being computed on a
distribution that is not continuous -- rho has a large atom at zero
(ANALYSIS.md F3: 47.2% of artifact loci below 0.001) and repeated values at the
resolution floor and at the ceiling ("10% of control loci sit at exactly
0.1803").
"""
import numpy as np
import pytest
from scipy import stats as sps

import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from pcana.stats import bca_ci, permutation_test


def _bca_ci_strict(x, stat=np.median, n_boot=10000, alpha=0.05, seed=0):
    """The pre-fix bca_ci: z0 from the strict proportion `mean(boots < t)`,
    with no tie term. Frozen here on purpose -- it is the baseline the tie
    correction is measured against, not a second implementation to maintain.
    Identical to bca_ci in every other respect, including the RNG stream.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 3:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    theta_hat = stat(x)
    boots = np.array([stat(x[rng.integers(0, n, n)]) for _ in range(n_boot)])

    prop = np.mean(boots < theta_hat)                       # <-- no tie term
    prop = min(max(prop, 1.0 / n_boot), 1.0 - 1.0 / n_boot)
    z0 = sps.norm.ppf(prop)

    jack = np.array([stat(np.delete(x, i)) for i in range(n)])
    jbar = jack.mean()
    num = ((jbar - jack) ** 3).sum()
    den = 6.0 * (((jbar - jack) ** 2).sum() ** 1.5)
    a = num / den if den != 0 else 0.0

    z_lo, z_hi = sps.norm.ppf(alpha / 2), sps.norm.ppf(1 - alpha / 2)
    def adj(z):
        return sps.norm.cdf(z0 + (z0 + z) / max(1e-12, (1 - a * (z0 + z))))
    lo, hi = adj(z_lo), adj(z_hi)
    return (float(np.quantile(boots, np.clip(lo, 0, 1))),
            float(np.quantile(boots, np.clip(hi, 0, 1))))


def rho_like(n=100, frac_zero=0.47, plateau=8, seed=11):
    """A caricature of the real rho distribution (ANALYSIS.md F3): an atom of
    fully-resolved loci at exactly zero, a plateau of loci sharing one value
    just above it, and a continuous upper mode carrying the residual mass.

    `frac_zero` of the vector is exact zeros. The median lands on the plateau,
    so a large share of bootstrap resamples returns *exactly* theta_hat -- which
    is the case Efron's strict z0 mishandles.
    """
    rng = np.random.default_rng(seed)
    nz = int(round(frac_zero * n))
    upper = np.sort(rng.uniform(0.05, 0.60, n - nz - plateau))
    return np.concatenate([np.zeros(nz), np.full(plateau, 0.0180), upper])


# --------------------------------------------------------------------------
# bca_ci tie correction
# --------------------------------------------------------------------------

def test_the_fixture_really_is_47_percent_zeros():
    x = rho_like()
    assert np.mean(x == 0.0) == pytest.approx(0.47)


@pytest.mark.parametrize("seed", [0, 1, 2, 3, 4])
def test_tie_correction_changes_the_ci_on_47_percent_zeros(seed):
    """The headline: on a vector with 47% zeros the tie correction moves the
    interval, and moves it a lot."""
    x = rho_like()
    lo_s, hi_s = _bca_ci_strict(x, seed=seed)
    lo_t, hi_t = bca_ci(x, seed=seed)

    assert (lo_t, hi_t) != (lo_s, hi_s), "tie correction had no effect"
    # the strict interval's upper limit sits at or barely above the plateau;
    # the corrected one reaches into the continuous upper mode
    assert hi_t > hi_s
    assert hi_t > 2.5 * hi_s
    assert hi_t == pytest.approx(0.121, abs=0.01)
    assert lo_t == 0.0 and lo_s == 0.0   # both pinned by the zero atom


def test_tie_correction_moves_z0_off_the_tie_mass():
    """Diagnostic for *why* the interval moves: half the bootstrap resamples
    return exactly theta_hat, and the strict formula counts none of them."""
    x = rho_like()
    n, n_boot = len(x), 10000
    rng = np.random.default_rng(0)
    boots = np.array([np.median(x[rng.integers(0, n, n)]) for _ in range(n_boot)])
    tie_mass = np.mean(boots == np.median(x))
    assert tie_mass > 0.4, f"fixture no longer generates ties ({tie_mass:.3f})"

    z0_strict = sps.norm.ppf(np.mean(boots < np.median(x)))
    z0_tied = sps.norm.ppf(np.mean(boots < np.median(x)) + 0.5 * tie_mass)
    assert z0_strict < -0.4          # spurious downward bias correction
    assert abs(z0_tied) < 0.2        # median-unbiased, as it should be


def test_tie_correction_is_a_noop_without_ties():
    """On a continuous statistic there are no ties, so the corrected z0 must
    reproduce the classical one exactly."""
    x = np.random.default_rng(4).lognormal(-3.0, 1.1, 60)
    assert bca_ci(x, stat=np.mean, seed=0) == _bca_ci_strict(x, stat=np.mean, seed=0)


def test_bca_ci_still_brackets_the_point_estimate():
    x = rho_like()
    lo, hi = bca_ci(x, seed=0)
    assert lo <= np.median(x) <= hi


def test_bca_ci_short_input_is_nan():
    lo, hi = bca_ci([1.0, 2.0])
    assert np.isnan(lo) and np.isnan(hi)


# --------------------------------------------------------------------------
# permutation_test sided
# --------------------------------------------------------------------------

def _two_samples(seed=3):
    rng = np.random.default_rng(seed)
    return rng.lognormal(-3.0, 1.2, 80), rng.lognormal(-3.4, 1.2, 90)


def test_default_is_two_sided_and_unchanged():
    """Guards the pre-registered criterion-1 number: the default path must be
    bit-identical to the code that produced p = 0.2417. The literal below was
    computed on the pre-`sided` implementation."""
    a, b = _two_samples()
    default = permutation_test(a, b, n_perm=2000, seed=5)
    assert default["sided"] == "two"
    assert default["p_value"] == pytest.approx(0.6296851574212894, rel=1e-12)
    assert default["observed_diff"] == pytest.approx(0.0013239622469452539, rel=1e-12)
    assert default["p_value"] == permutation_test(
        a, b, n_perm=2000, seed=5, sided="two")["p_value"]


def test_sided_does_not_perturb_the_observed_statistic():
    a, b = _two_samples()
    diffs = {permutation_test(a, b, n_perm=500, seed=5, sided=s)["observed_diff"]
             for s in ("two", "greater", "less")}
    assert len(diffs) == 1


def test_one_sided_splits_the_two_sided_p():
    """obs > 0 here, so 'greater' is the supported direction and must be the
    smaller p; the two tails must account for the whole null."""
    a, b = _two_samples()
    kw = dict(n_perm=2000, seed=5)
    p_two = permutation_test(a, b, sided="two", **kw)["p_value"]
    p_gt = permutation_test(a, b, sided="greater", **kw)["p_value"]
    p_lt = permutation_test(a, b, sided="less", **kw)["p_value"]

    assert permutation_test(a, b, **kw)["observed_diff"] > 0
    assert p_gt < p_lt
    assert p_gt <= p_two
    # both tails count d == obs, hence the 2/(n_perm+1) slack
    assert p_gt + p_lt == pytest.approx(1.0, abs=3.0 / 2001)


def test_sided_direction_follows_the_data():
    """Swapping the arguments swaps which tail is small."""
    a, b = _two_samples()
    kw = dict(n_perm=2000, seed=5)
    fwd = permutation_test(a, b, sided="greater", **kw)["p_value"]
    rev = permutation_test(b, a, sided="greater", **kw)["p_value"]
    assert fwd < 0.5 < rev


def test_sided_rejects_unknown_alternative():
    a, b = _two_samples()
    with pytest.raises(ValueError, match="sided"):
        permutation_test(a, b, n_perm=10, sided="one-tailed")
