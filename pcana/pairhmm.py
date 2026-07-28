"""Three-state pair-HMM, log-space forward algorithm.

States: M (match/mismatch, consumes ref+read), I (insertion, consumes read),
D (deletion, consumes ref). Gap-open and gap-extend probabilities are indexed
by reference position, which is where the homopolymer awareness enters.

`forward_loglik(ref, read, quals, model)` returns log P(read | ref, model)
under global alignment of the read segment to the reference window. That single
scalar is all Stage 2 needs: the tract-length posterior is a ratio of these
likelihoods across competing reference hypotheses.
"""
from __future__ import annotations

import numpy as np

NEG_INF = -np.inf


def _logaddexp3(a, b, c):
    m = np.maximum(np.maximum(a, b), c)
    finite = np.isfinite(m)
    out = np.full_like(m, NEG_INF, dtype=float)
    if np.any(finite):
        am = np.where(finite, a - m, NEG_INF)
        bm = np.where(finite, b - m, NEG_INF)
        cm = np.where(finite, c - m, NEG_INF)
        s = np.exp(np.where(np.isfinite(am), am, NEG_INF)) \
            + np.exp(np.where(np.isfinite(bm), bm, NEG_INF)) \
            + np.exp(np.where(np.isfinite(cm), cm, NEG_INF))
        out = np.where(finite, m + np.log(s), NEG_INF)
    return out


def _logaddexp2s(a: float, b: float) -> float:
    if a == NEG_INF:
        return b
    if b == NEG_INF:
        return a
    m = a if a > b else b
    return m + np.log(np.exp(a - m) + np.exp(b - m))


def forward_loglik(ref: str, read: str, quals, model) -> float:
    """log P(read | ref) under the pair-HMM with the given emission model."""
    n, m = len(ref), len(read)
    if n == 0 or m == 0:
        return NEG_INF

    quals = np.asarray(quals, dtype=float)
    lp_match = model.match_logp(ref, read, quals)      # (n, m)
    lp_ins = model.ins_logp(read, quals)                # (m,)
    l_open = model.del_logp(ref)                        # (n,)
    l_ext = model.ext_logp(ref)                         # (n,)

    p_open = np.exp(l_open)
    p_ext = np.exp(l_ext)
    # transitions out of M at ref position i: two gap types + stay
    tM_M = np.log(np.clip(1.0 - 2.0 * p_open, 1e-12, None))
    tM_I = l_open
    tM_D = l_open
    tI_I = l_ext
    tI_M = np.log(np.clip(1.0 - p_ext, 1e-12, None))
    tD_D = l_ext
    tD_M = np.log(np.clip(1.0 - p_ext, 1e-12, None))

    M = np.full((n + 1, m + 1), NEG_INF)
    I = np.full((n + 1, m + 1), NEG_INF)
    D = np.full((n + 1, m + 1), NEG_INF)
    M[0, 0] = 0.0

    # first column: pure deletion prefix
    for i in range(1, n + 1):
        D[i, 0] = _logaddexp2s(M[i - 1, 0] + tM_D[i - 1], D[i - 1, 0] + tD_D[i - 1])
    # first row: pure insertion prefix
    for j in range(1, m + 1):
        I[0, j] = _logaddexp2s(M[0, j - 1] + tM_I[0], I[0, j - 1] + tI_I[0]) + lp_ins[j - 1]

    for i in range(1, n + 1):
        im1 = i - 1
        # M row: depends only on row i-1, fully vectorised
        M[i, 1:] = lp_match[im1, :] + _logaddexp3(
            M[im1, :m] + tM_M[im1],
            I[im1, :m] + tI_M[im1],
            D[im1, :m] + tD_M[im1],
        )
        # D row: depends only on row i-1, fully vectorised (emits nothing)
        a = M[im1, :] + tM_D[im1]
        b = D[im1, :] + tD_D[im1]
        mx = np.maximum(a, b)
        with np.errstate(invalid="ignore"):
            D[i, :] = np.where(
                np.isfinite(mx),
                mx + np.log(np.exp(a - mx) + np.exp(b - mx)),
                NEG_INF,
            )
        # I row: sequential in j (depends on same row, previous column)
        Mi = M[i]
        Ii = I[i]
        to_i = tM_I[im1]
        ext_i = tI_I[im1]
        for j in range(1, m + 1):
            Ii[j] = _logaddexp2s(Mi[j - 1] + to_i, Ii[j - 1] + ext_i) + lp_ins[j - 1]

    end = _logaddexp2s(_logaddexp2s(M[n, m], I[n, m]), D[n, m])
    return float(end)


def viterbi_indel_count(ref: str, read: str, quals, model) -> int:
    """Net indel count on the single best path. Used only as the MAP baseline
    (B1 / A4) so that marginalisation can be ablated against it."""
    n, m = len(ref), len(read)
    quals = np.asarray(quals, dtype=float)
    lp_match = model.match_logp(ref, read, quals)
    lp_ins = model.ins_logp(read, quals)
    l_open, l_ext = model.del_logp(ref), model.ext_logp(ref)
    p_open, p_ext = np.exp(l_open), np.exp(l_ext)
    tM_M = np.log(np.clip(1.0 - 2.0 * p_open, 1e-12, None))
    tI_M = tD_M = np.log(np.clip(1.0 - p_ext, 1e-12, None))

    V = np.full((n + 1, m + 1, 3), NEG_INF)   # 0=M 1=I 2=D
    B = np.zeros((n + 1, m + 1, 3), dtype=np.int8)
    V[0, 0, 0] = 0.0
    for i in range(n + 1):
        for j in range(m + 1):
            if i == 0 and j == 0:
                continue
            if i > 0 and j > 0:
                cands = (V[i - 1, j - 1, 0] + tM_M[i - 1],
                         V[i - 1, j - 1, 1] + tI_M[i - 1],
                         V[i - 1, j - 1, 2] + tD_M[i - 1])
                k = int(np.argmax(cands))
                V[i, j, 0] = cands[k] + lp_match[i - 1, j - 1]
                B[i, j, 0] = k
            if j > 0:
                cands = (V[i, j - 1, 0] + l_open[min(i, n - 1)],
                         V[i, j - 1, 1] + l_ext[min(i, n - 1)])
                k = int(np.argmax(cands))
                V[i, j, 1] = cands[k] + lp_ins[j - 1]
                B[i, j, 1] = 0 if k == 0 else 1
            if i > 0:
                cands = (V[i - 1, j, 0] + l_open[i - 1],
                         V[i - 1, j, 2] + l_ext[i - 1])
                k = int(np.argmax(cands))
                V[i, j, 2] = cands[k] + 0.0
                B[i, j, 2] = 0 if k == 0 else 2

    state = int(np.argmax(V[n, m]))
    i, j, net = n, m, 0
    while (i, j) != (0, 0):
        prev = int(B[i, j, state])
        if state == 0:
            i, j = i - 1, j - 1
        elif state == 1:
            j -= 1
            net += 1
        else:
            i -= 1
            net -= 1
        state = prev
    return net
