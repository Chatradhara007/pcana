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


def stratified_class_effect(rho, is_artifact, tract_len, depth,
                            n_perm: int = 10000, seed: int = 0):
    """Single pre-specified primary test for the artifact-vs-genuine contrast.

    F1 in ANALYSIS.md showed the raw class comparison is confounded by tract
    length (genuine loci are systematically longer, and rho rises with tract
    length), and the exploratory fix used there -- 60 random 1:1 matching
    draws, reporting the spread -- is itself a distribution of post-hoc
    matching draws, not a single pre-registered test.

    This replaces it with one fit: rho ~ 1 + is_artifact + tract_len + depth
    (ordinary least squares), with the significance of the is_artifact
    coefficient assessed by permuting the class label only (tract_len and
    depth held fixed to their observed per-locus values) and refitting.
    There is exactly one design matrix and one test statistic; the only
    randomness is the permutation null, which is seeded.
    """
    y = np.asarray(rho, float)
    cls = np.asarray(is_artifact, float)
    tl = np.asarray(tract_len, float)
    dp = np.asarray(depth, float)
    n = len(y)
    if n < 8:
        return {"class_coef": float("nan"), "p_value": float("nan"), "n": n}

    ones = np.ones(n)

    def fit_coef(c):
        X = np.column_stack([ones, c, tl, dp])
        beta, *_ = np.linalg.lstsq(X, y, rcond=None)
        return float(beta[1])

    obs = fit_coef(cls)
    rng = np.random.default_rng(seed)
    null = np.empty(n_perm)
    for p in range(n_perm):
        null[p] = fit_coef(rng.permutation(cls))
    p_value = (np.sum(np.abs(null) >= abs(obs)) + 1) / (n_perm + 1)
    return {"class_coef": obs, "p_value": float(p_value), "n": n,
            "null_mean": float(null.mean()), "null_sd": float(null.std())}


def negative_control_permutation(rho, is_artifact, tract_len, depth,
                                 n_perm: int = 200, seed: int = 0):
    """Sanity check that must fail: relabel classes uniformly at random (not
    tied to any real covariate) and confirm the primary test above reports no
    effect on average. A pipeline bug that manufactures a class difference out
    of construction artifacts (as the pre-fix control class did) will keep
    showing an effect here; a correctly specified design will not."""
    y = np.asarray(rho, float)
    tl = np.asarray(tract_len, float)
    dp = np.asarray(depth, float)
    n = len(y)
    rng = np.random.default_rng(seed)
    n_sig = 0
    coefs = []
    for _ in range(n_perm):
        fake_cls = rng.integers(0, 2, size=n).astype(float)
        r = stratified_class_effect(y, fake_cls, tl, dp, n_perm=200,
                                    seed=int(rng.integers(0, 2**31 - 1)))
        coefs.append(r["class_coef"])
        n_sig += int(r["p_value"] < 0.05)
    return {"n_draws": n_perm, "fraction_significant": n_sig / n_perm,
            "mean_coef": float(np.mean(coefs))}


def summarize(x, label: str, seed: int = 0):
    x = np.asarray(x, float)
    lo, hi = bca_ci(x, np.median, seed=seed)
    q1, q3 = np.percentile(x, [25, 75])
    return {"class": label, "n": len(x), "median": float(np.median(x)),
            "iqr_lo": float(q1), "iqr_hi": float(q3), "ci_lo": lo, "ci_hi": hi}
