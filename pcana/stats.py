"""Statistics required by Sec. VI-C: BCa bootstrap intervals and paired
permutation tests. "No result reported without an interval."
"""
from __future__ import annotations

import numpy as np
from scipy import stats as sps


def bca_ci(x, stat=np.median, n_boot: int = 10000, alpha: float = 0.05, seed: int = 0):
    """Bias-corrected and accelerated bootstrap interval."""
    x = np.asarray(x, dtype=float)
    n = len(x)
    if n < 3:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(seed)
    theta_hat = stat(x)
    boots = np.array([stat(x[rng.integers(0, n, n)]) for _ in range(n_boot)])

    prop = np.mean(boots < theta_hat)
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


def permutation_test(a, b, stat=np.median, n_perm: int = 10000, seed: int = 0):
    """Two-sample permutation test on a difference of statistics.
    This is the test behind falsification criterion 1."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    obs = stat(a) - stat(b)
    pooled = np.concatenate([a, b])
    na = len(a)
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(n_perm):
        rng.shuffle(pooled)
        d = stat(pooled[:na]) - stat(pooled[na:])
        if abs(d) >= abs(obs):
            count += 1
    return {"observed_diff": float(obs), "p_value": (count + 1) / (n_perm + 1)}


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
