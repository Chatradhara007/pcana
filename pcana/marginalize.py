"""Stage 3 interface: turn a tract-length posterior into a marginalised
presentation score. Everything here is a thin wrapper -- the point is that once
Stage 2 gives you P(k | R), Eq. (4) is a dot product.
"""
from __future__ import annotations

from typing import Callable, Dict, List, Sequence

import numpy as np

from .posterior import LocusPosterior

CODON = {}
_bases = "TCAG"
_aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
_i = 0
for a in _bases:
    for b in _bases:
        for c in _bases:
            CODON[a + b + c] = _aas[_i]
            _i += 1


def translate(dna: str) -> str:
    dna = dna.upper().replace("U", "T")
    prot = []
    for i in range(0, len(dna) - 2, 3):
        aa = CODON.get(dna[i : i + 3], "X")
        if aa == "*":
            break
        prot.append(aa)
    return "".join(prot)


def peptides_from_hypothesis(cds_window: str, tract_start: int, tract_end: int,
                             base: str, k: int, frame_offset: int = 0,
                             pep_len: int = 9) -> List[str]:
    """T (Eq. 1) made concrete: rebuild the CDS with tract length k, translate
    in the implied frame, and tile pep_len-mers spanning the edit."""
    seq = cds_window[:tract_start] + base * k + cds_window[tract_end:]
    prot = translate(seq[frame_offset:])
    if len(prot) < pep_len:
        return []
    return [prot[i : i + pep_len] for i in range(len(prot) - pep_len + 1)]


def marginal_presentation(lp: LocusPosterior, cds_window: str, tract_start: int,
                          tract_end: int, base: str,
                          predictor: Callable[[Sequence[str]], np.ndarray],
                          pep_len: int = 9, frame_offset: int = 0) -> Dict:
    """Eq. (4) plus the reporting triple of Eq. (7).

    `predictor` is BigMHC / NetMHCpan wrapped to take a list of peptides and
    return one score per peptide. We take the max over the tiled window as the
    locus-level score, which is what a ranking pipeline consumes.
    """
    scores, peps_by_k = [], {}
    for k in lp.ks:
        peps = peptides_from_hypothesis(cds_window, tract_start, tract_end,
                                        base, int(k), frame_offset, pep_len)
        peps_by_k[int(k)] = peps
        scores.append(float(np.max(predictor(peps))) if peps else 0.0)
    scores = np.asarray(scores)

    s = float((lp.post * scores).sum())
    s_map = float(scores[int(np.argmax(lp.post))])
    rho = lp.rho
    return {
        "s_marginal": s,          # Eq. (4)
        "s_map": s_map,           # Eq. (3), the B1/A4 baseline
        "s_lower": s,             # no truncation here, so MB = 1 and s- = s
        "rho": rho,               # Eq. (7) third element
        "prop1_holds": abs(s - s_map) <= rho + 1e-9,
        "scores_by_k": dict(zip([int(k) for k in lp.ks], scores.tolist())),
        "peptides_by_k": peps_by_k,
    }


def stub_predictor(hydrophobic_bonus: float = 0.05):
    """Placeholder f for pipeline testing only. Replace with BigMHC before any
    number leaves this repository."""
    def f(peps: Sequence[str]) -> np.ndarray:
        if not peps:
            return np.array([0.0])
        out = []
        for p in peps:
            h = sum(c in "AILMFWVY" for c in p) / max(1, len(p))
            out.append(min(1.0, 0.15 + hydrophobic_bonus * h * 10))
        return np.array(out)
    return f
