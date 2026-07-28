"""Homopolymer and simple-tandem-repeat discovery.

Stage 2 needs the set of loci where the paper claims its method can act:
homopolymer runs >= 8 bp (Sec. I-A) plus short tandem repeats.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Iterator, List


@dataclass
class Tract:
    chrom: str
    start: int          # 0-based, inclusive
    end: int            # 0-based, exclusive
    base: str
    length: int
    kind: str = "homopolymer"
    unit: str = ""

    @property
    def key(self) -> str:
        return f"{self.chrom}:{self.start}-{self.end}:{self.base}{self.length}"


def find_homopolymers(seq: str, chrom: str = "chr", min_len: int = 8,
                      offset: int = 0) -> List[Tract]:
    out: List[Tract] = []
    n = len(seq)
    i = 0
    while i < n:
        j = i
        while j + 1 < n and seq[j + 1].upper() == seq[i].upper():
            j += 1
        L = j - i + 1
        if L >= min_len and seq[i].upper() in "ACGT":
            out.append(Tract(chrom, offset + i, offset + j + 1,
                             seq[i].upper(), L, "homopolymer"))
        i = j + 1
    return out


def find_tandem_repeats(seq: str, chrom: str = "chr", unit_max: int = 6,
                        min_copies: int = 4, offset: int = 0) -> List[Tract]:
    """Naive exact STR scan. Adequate for a Stage 2 locus list; swap in
    TRF or `pytrf` output for the production run."""
    out: List[Tract] = []
    n = len(seq)
    i = 0
    while i < n:
        best = None
        for u in range(2, unit_max + 1):
            if i + u > n:
                break
            unit = seq[i : i + u].upper()
            if len(set(unit)) == 1:
                continue  # that's a homopolymer, handled elsewhere
            copies = 1
            j = i + u
            while j + u <= n and seq[j : j + u].upper() == unit:
                copies += 1
                j += u
            if copies >= min_copies and (best is None or (j - i) > (best[1] - best[0])):
                best = (i, j, unit, copies)
        if best:
            s, e, unit, copies = best
            out.append(Tract(chrom, offset + s, offset + e, unit[0], e - s,
                             "tandem_repeat", unit))
            i = e
        else:
            i += 1
    return out


def find_clean_controls(seq: str, chrom: str = "chr", window: int = 60,
                        max_run: int = 3, stride: int = 200,
                        offset: int = 0) -> List[Tract]:
    """High-complexity control loci: no run longer than `max_run` in the window.
    These populate the third row of Table III."""
    out: List[Tract] = []
    for s in range(0, max(0, len(seq) - window), stride):
        w = seq[s : s + window].upper()
        runs = find_homopolymers(w, chrom, min_len=max_run + 1)
        if not runs and set(w) <= set("ACGT"):
            out.append(Tract(chrom, offset + s, offset + s + window,
                             "N", window, "clean_control"))
    return out
