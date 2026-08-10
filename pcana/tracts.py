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
                        offset: int = 0, min_run: int = 2) -> List[Tract]:
    """High-complexity control loci: a genuine short homopolymer of `min_run`
    to `max_run` bp sitting inside a `window`-bp stretch that contains no run
    longer than `max_run`. These populate the third row of Table III.

    The tract returned is *the homopolymer*, not the window. That is what makes
    a control the same kind of object as an artifact or genuine locus: it is a
    real run of `length` copies of `base`, so `seq[start:end] == base * length`
    holds and the reference is a member of the hypothesis set
    `posterior.build_hypotheses` builds around it. The control then differs from
    the homopolymer classes only in tract length and sequence context, which is
    the contrast Table III is meant to draw.

    The previous version returned the 60 bp window itself with `base="N"` and
    `length=window`; `build_loci` then declared the two bases at the window
    midpoint to be a tract of `base = seq[midpoint]`, which in a high-complexity
    window they usually are not. 78% of control loci came out malformed and the
    posterior, having no reference hypothesis to fall back on, called
    non-reference at 78% of them -- see ANALYSIS.md F2.

    Among the qualifying runs in a window the one nearest the window centre is
    chosen, longest first among ties, so the flanks `build_loci` adds stay inside
    the region that was actually screened for high complexity.
    """
    out: List[Tract] = []
    centre = window / 2.0
    for s in range(0, max(0, len(seq) - window), stride):
        w = seq[s : s + window].upper()
        if set(w) > set("ACGT"):
            continue                      # N or soft-masked; not interpretable
        runs = find_homopolymers(w, chrom, min_len=1)
        if any(r.length > max_run for r in runs):
            continue                      # not a high-complexity window
        cands = [r for r in runs if min_run <= r.length <= max_run]
        if not cands:
            continue
        r = min(cands, key=lambda t: (abs(t.start + t.length / 2.0 - centre),
                                      -t.length))
        out.append(Tract(chrom, offset + s + r.start, offset + s + r.start + r.length,
                         r.base, r.length, "clean_control"))
    return out
