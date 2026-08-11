"""Statistics required by Sec. VI-C: BCa bootstrap intervals and paired
permutation tests. "No result reported without an interval."
"""
from __future__ import annotations

import numpy as np
from scipy import stats as sps


def bca_ci(x, stat=np.median, n_boot: int = 10000, alpha: float = 0.05, seed: int = 0):
    """Bias-corrected and accelerated bootstrap interval.

    The bias correction z0 uses the tie-corrected (mid-p) proportion

        P(theta* < theta_hat) + 0.5 * P(theta* == theta_hat)

    rather than the strict `P(theta* < theta_hat)` of Efron's original
    formulation. The two agree when the bootstrap distribution is continuous.
    They do not agree here: rho is a discrete-ish statistic with a large atom at
    zero (ANALYSIS.md F3 -- 47% of artifact loci sit below 0.001), so with
    `stat=np.median` a substantial fraction of resamples returns *exactly*
    theta_hat. Counting that atom as strictly-below drives `prop` down, z0
    negative, and shifts the whole interval toward zero: the interval reports a
    downward bias that is an artifact of ties, not of the sampling distribution.
    Splitting the atom is the standard fix and is what makes z0 -> 0 for a
    median-unbiased statistic.
    """
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 3:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    theta_hat = stat(x)
    boots = np.array([stat(x[rng.integers(0, n, n)]) for _ in range(n_boot)])

    prop = np.mean(boots < theta_hat) + 0.5 * np.mean(boots == theta_hat)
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


def permutation_test(a, b, stat=np.median, n_perm: int = 10000, seed: int = 0,
                     sided: str = "two"):
    """Two-sample permutation test on `stat(a) - stat(b)`.
    This is the test behind falsification criterion 1.

    `sided` selects the alternative:

        "two"      |d| >= |obs|      stat(a) != stat(b)
        "greater"   d  >=  obs       stat(a)  > stat(b)
        "less"      d  <=  obs       stat(a)  < stat(b)

    The default stays two-sided, which is what produced the pre-registered
    criterion-1 number (PREREGISTRATION.md: median delta-rho = -0.0031,
    p = 0.2417). The paper predicts a direction -- rho higher at artifacts than
    at genuine frameshifts -- so `sided="greater"` on (artifact, genuine) is the
    directional form of that hypothesis. It was not pre-specified. Any p-value
    obtained from it is POST-HOC and must be labelled as such wherever it is
    reported; it may not replace the pre-registered line.
    """
    if sided not in ("two", "greater", "less"):
        raise ValueError(f"sided must be 'two', 'greater' or 'less', got {sided!r}")
    a, b = np.asarray(a, float), np.asarray(b, float)
    obs = stat(a) - stat(b)
    pooled = np.concatenate([a, b])
    na = len(a)
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(n_perm):
        rng.shuffle(pooled)
        d = stat(pooled[:na]) - stat(pooled[na:])
        if (abs(d) >= abs(obs) if sided == "two" else
                (d >= obs if sided == "greater" else d <= obs)):
            count += 1
    return {"observed_diff": float(obs), "sided": sided,
            "p_value": (count + 1) / (n_perm + 1)}


def paired_permutation(x, y, n_perm: int = 10000, seed: int = 0):
    """Paired test for A3 vs B1 style comparisons (Sec. VI-C)."""
    d = np.asarray(x, float) - np.asarray(y, float)
    obs = d.mean()
    rng = np.random.default_rng(seed)
    signs = rng.choice([-1.0, 1.0], size=(n_perm, len(d)))
    null = (signs * d).mean(axis=1)
    p = (np.sum(np.abs(null) >= abs(obs)) + 1) / (n_perm + 1)
    return {"observed_diff": float(obs), "p_value": float(p)}


def summarize(x, label: str, seed: int = 0):
    x = np.asarray(x, float)
    lo, hi = bca_ci(x, np.median, seed=seed)
    q1, q3 = np.percentile(x, [25, 75])
    return {"class": label, "n": len(x), "median": float(np.median(x)),
            "iqr_lo": float(q1), "iqr_hi": float(q3), "ci_lo": lo, "ci_hi": hi}
