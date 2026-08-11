"""Emission / gap-cost models. These are the E0-E3 plug-in components of Sec. IV-B.

Each model exposes the same three methods, so the A1/A2/A3 ablation is a
one-line swap in the driver script.
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass, field

import numpy as np

LOG4 = math.log(4.0)


def phred_to_perr(q: np.ndarray) -> np.ndarray:
    return np.power(10.0, -np.asarray(q, dtype=float) / 10.0)


class EmissionModel:
    """Interface.

    match_logp(ref, read, quals) -> (n, m) matrix of log P(read_j | ref_i, match)
    del_logp(ref)  -> (n,) log P(open a deletion at ref position i)
    ext_logp(ref)  -> (n,) log P(extend a gap at ref position i)
    """

    name = "base"

    def match_logp(self, ref, read, quals):
        raise NotImplementedError

    def del_logp(self, ref):
        raise NotImplementedError

    def ext_logp(self, ref):
        raise NotImplementedError

    # insertions emit a base from the background distribution
    def ins_logp(self, read, quals):
        return np.full(len(read), -LOG4)


def _encode(seq: str) -> np.ndarray:
    lut = {"A": 0, "C": 1, "G": 2, "T": 3}
    return np.array([lut.get(c.upper(), 4) for c in seq], dtype=np.int8)


def _tract_lengths(ref: str) -> np.ndarray:
    """For each position, the length of the homopolymer run containing it."""
    n = len(ref)
    out = np.ones(n, dtype=int)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and ref[j + 1] == ref[i]:
            j += 1
        out[i : j + 1] = j - i + 1
        i = j + 1
    return out


@dataclass
class E0Static(EmissionModel):
    """Classical affine gap, context-free. The baseline that ignores homopolymers."""

    p_sub: float = 0.005
    p_gap_open: float = 0.008
    p_gap_ext: float = 0.40
    name: str = "E0-static"

    def match_logp(self, ref, read, quals):
        r = _encode(ref)[:, None]
        q = _encode(read)[None, :]
        eq = r == q
        lp_match = math.log(1.0 - self.p_sub)
        lp_mis = math.log(self.p_sub / 3.0)
        return np.where(eq, lp_match, lp_mis)

    def del_logp(self, ref):
        return np.full(len(ref), math.log(self.p_gap_open))

    def ext_logp(self, ref):
        return np.full(len(ref), math.log(self.p_gap_ext))


@dataclass
class E1Phred(EmissionModel):
    """Basecaller quality scores. E1 in the paper -- the ablation that matters most.

    Phred q is a per-base error probability. We use it for the substitution
    emission directly, and let the gap-open probability track the local mean
    error rate of the read, which is the only indel signal Phred carries.
    """

    p_gap_open_floor: float = 0.004
    p_gap_ext: float = 0.40
    gap_scale: float = 1.0
    name: str = "E1-phred"

    def match_logp(self, ref, read, quals):
        perr = np.clip(phred_to_perr(quals), 1e-6, 0.75)
        r = _encode(ref)[:, None]
        q = _encode(read)[None, :]
        eq = r == q
        lp_match = np.log(1.0 - perr)[None, :]
        lp_mis = np.log(perr / 3.0)[None, :]
        return np.where(eq, lp_match, lp_mis)

    def del_logp(self, ref):
        # No per-reference-position information; constant floor.
        return np.full(len(ref), math.log(self.p_gap_open_floor * self.gap_scale))

    def ext_logp(self, ref):
        return np.full(len(ref), math.log(self.p_gap_ext))


@dataclass
class E2Homopolymer(EmissionModel):
    """Gap cost conditioned on homopolymer tract length and base identity.

    `table` maps (base, tract_length) -> P(indel). Defaults are a parametric
    stand-in; call `fit_from_counts` to replace them with an empirical table
    estimated from held-out alignments (Sec. IV-B, E2).
    """

    p_sub: float = 0.005
    p_gap_ext: float = 0.55
    base_rate: float = 0.006
    # P(>=1 indel anywhere in a tract of length L)
    #   ~= base_rate * exp(growth * max(0, L - knee))
    growth: float = 0.42
    knee: int = 4
    cap: float = 0.35
    per_pos_cap: float = 0.06
    table: dict = field(default_factory=dict)
    use_quals: bool = True
    name: str = "E2-homopolymer"

    def tract_rate(self, base: str, L: int) -> float:
        """Tract-level indel probability -- the quantity an empirical error
        table actually measures."""
        if (base, L) in self.table:
            return self.table[(base, L)]
        if L in self.table:
            return self.table[L]
        return min(self.cap, self.base_rate * math.exp(self.growth * max(0, L - self.knee)))

    def _rate(self, base: str, L: int) -> float:
        """Per-position gap-open probability.

        The empirical literature reports indel rates *per tract*, but the
        pair-HMM consumes a *per-position* transition probability. Feeding a
        tract-level rate straight into the transition is a units error, and a
        severe one: because transitions out of M must sum to 1, a gap-open of
        0.3 makes tM_M = log(1 - 0.6) = -0.92 nats per base, so every extra
        base of tract length carries a ~1-nat penalty and the posterior
        collapses onto the shortest hypothesis regardless of the data.
        Convert properly:  p_pos = 1 - (1 - p_tract)^(1/L).
        """
        L = max(1, L)
        p_tract = self.tract_rate(base, L)
        p_pos = 1.0 - (1.0 - p_tract) ** (1.0 / L)
        return float(min(self.per_pos_cap, max(1e-5, p_pos)))

    def fit_from_counts(self, counts: dict) -> None:
        """counts: {(base, tract_len): (n_indel, n_obs)} from held-out alignments."""
        for key, (n_ind, n_obs) in counts.items():
            if n_obs > 0:
                # Laplace-smoothed
                self.table[key] = (n_ind + 0.5) / (n_obs + 1.0)

    def match_logp(self, ref, read, quals):
        if self.use_quals:
            return E1Phred().match_logp(ref, read, quals)
        return E0Static(p_sub=self.p_sub).match_logp(ref, read, quals)

    def del_logp(self, ref):
        L = _tract_lengths(ref)
        return np.array([math.log(self._rate(ref[i], int(L[i]))) for i in range(len(ref))])

    def ext_logp(self, ref):
        L = _tract_lengths(ref)
        # extension is cheaper inside long tracts
        e = np.clip(self.p_gap_ext + 0.03 * np.maximum(0, L - self.knee), 0.05, 0.90)
        return np.log(e)


@dataclass
class E3Learned(EmissionModel):
    """Slot for the learned context model (Terror / DNABERT-2).

    Deliberately not implemented here. It takes a precomputed per-position
    array of P(del) so the transformer stays off the critical path, exactly as
    Remark 2 argues it should. Produce `pdel_track` offline, load it, run A3.
    """

    pdel_track: np.ndarray = None
    ref_offset: int = 0
    fallback: EmissionModel = field(default_factory=E2Homopolymer)
    p_gap_ext: float = 0.55
    name: str = "E3-learned"

    def match_logp(self, ref, read, quals):
        return self.fallback.match_logp(ref, read, quals)

    def del_logp(self, ref):
        if self.pdel_track is None:
            return self.fallback.del_logp(ref)
        sl = self.pdel_track[self.ref_offset : self.ref_offset + len(ref)]
        return np.log(np.clip(sl, 1e-6, 0.5))

    def ext_logp(self, ref):
        return np.full(len(ref), math.log(self.p_gap_ext))


def e2_from_fit(path: str) -> E2Homopolymer:
    """Build an E2Homopolymer from the JSON that scripts/07_fit_e2.py writes.

    Two things are restored, and both matter. The `table` gives an empirical
    P(indel) for every (base, tract_length) cell that met the observation
    threshold. The `parametric` block replaces base_rate / growth / knee / cap,
    which govern every cell the fit did *not* cover -- long tracts, mostly, which
    is exactly where the hand-set exponential was least trustworthy and most
    load-bearing. Loading only the table would leave the tail hand-set.

    JSON cannot key on tuples, so the table travels as a list of records.
    """
    import json
    with open(path) as fh:
        fit = json.load(fh)
    m = E2Homopolymer()
    m.table = {(r["base"], int(r["tract_len"])): float(r["p_indel"])
               for r in fit["table"]}
    par = fit.get("parametric") or {}
    for k in ("base_rate", "growth", "knee", "cap"):
        if par.get(k) is not None:
            setattr(m, k, type(getattr(m, k))(par[k]))
    m.name = f"E2-homopolymer(fitted:{os.path.basename(path)})"
    return m


MODELS = {
    "E0": E0Static,
    "E1": E1Phred,
    "E2": E2Homopolymer,
    "E3": E3Learned,
}
