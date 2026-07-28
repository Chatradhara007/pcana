"""Synthetic reads with an R10.4.1-shaped error profile.

Purpose is validation of the implementation only, never evaluation. The paper
is explicit about this (Sec. VI-A, footnote on DeepSimulator): training and
testing on the same simulator measures whether you learned the simulator.

Here the simulator serves one legitimate role -- it gives you ground-truth
tract lengths so you can verify the posterior concentrates correctly and that
rho behaves as Proposition 3 requires, before spending a month on SRA
downloads.
"""
from __future__ import annotations

import numpy as np

BASES = "ACGT"


def _hp_indel_rate(L: int, base_rate: float = 0.004, knee: int = 4,
                   growth: float = 0.45, cap: float = 0.35) -> float:
    """Per-tract indel probability rising with tract length. Shaped to match the
    qualitative R10.4.1 finding: low through ~8 bp, degrading sharply past ~10."""
    return float(min(cap, base_rate * np.exp(growth * max(0, L - knee))))


def random_reference(n: int, rng, hp_bias: float = 0.0) -> str:
    seq = []
    while len(seq) < n:
        b = BASES[rng.integers(4)]
        run = 1
        if rng.random() < hp_bias:
            run = int(rng.integers(6, 14))
        seq.extend([b] * run)
    return "".join(seq[:n])


def simulate_read(hap: str, rng, sub_rate: float = 0.005,
                  mean_q: float = 20.0, q_sd: float = 6.0):
    """Emit a read from a haplotype with homopolymer-dependent indels."""
    out, quals = [], []
    i, n = 0, len(hap)
    while i < n:
        j = i
        while j + 1 < n and hap[j + 1] == hap[i]:
            j += 1
        L = j - i + 1
        b = hap[i]
        obs_L = L
        if L >= 2:
            r = _hp_indel_rate(L)
            if rng.random() < r:
                # magnitude grows slowly with tract length
                mag = 1 + int(rng.random() < 0.15 * max(0, L - 8))
                obs_L = max(1, L + (mag if rng.random() < 0.35 else -mag))
        for _ in range(obs_L):
            c = b
            if rng.random() < sub_rate:
                c = BASES[(BASES.index(b) + 1 + rng.integers(3)) % 4]
            out.append(c)
            q = np.clip(rng.normal(mean_q - (6.0 if L >= 8 else 0.0), q_sd), 4, 40)
            quals.append(q)
        i = j + 1
    return "".join(out), np.array(quals)


def make_locus(rng, k_true: int, base: str = "A", flank: int = 30,
               depth: int = 25, sub_rate: float = 0.005, mean_q: float = 20.0):
    """One homopolymer locus: haplotype, reference window, and a read pileup.

    `k_true` is the real tract length. The reference window is built at k_true
    for a 'genuine' locus; call with a shifted reference to model a locus where
    the truth differs from the reference.
    """
    left = random_reference(flank, rng)
    right = random_reference(flank, rng)
    hap = left + base * k_true + right
    reads = [simulate_read(hap, rng, sub_rate, mean_q) for _ in range(depth)]
    return {"hap": hap, "left": left, "right": right, "base": base,
            "k_true": k_true, "reads": reads}
