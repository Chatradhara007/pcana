"""E2 error-table fitting (scripts/07_fit_e2.py).

E2's gap costs were a hand-set exponential -- base_rate=0.006, growth=0.42,
knee=4, numbers nobody measured -- and `E2Homopolymer.fit_from_counts`, the hook
for replacing them, was never called. The test that matters here is recovery: on
a synthetic chromosome where the homopolymer indel rate is known by
construction, does the fitted table return that rate?
"""
import importlib.util
import json
import math
import os
import random
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from pcana import emissions as em
from pcana.tracts import find_homopolymers

BASES = "ACGT"


def _mod():
    path = os.path.join(ROOT, "scripts", "07_fit_e2.py")
    spec = importlib.util.spec_from_file_location("_fit_e2", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


FIT = _mod()


def p_true(L):
    """The rate the fixture injects."""
    return min(0.5, 0.012 * math.exp(0.38 * max(0, L - 4)))


# --------------------------------------------------------------------------
# run finding
# --------------------------------------------------------------------------

def test_find_runs_agrees_with_find_homopolymers():
    """The vectorised scan exists only for speed over whole chromosomes; if it
    disagrees with the library version the whole table is off."""
    rng = random.Random(3)
    seq = "".join(rng.choice("ACGT") for _ in range(20_000))
    starts, lengths, bases = FIT.find_runs(seq)
    mine = sorted(zip(starts.tolist(), lengths.tolist(), bases.tolist()))
    theirs = sorted((t.start, t.length, t.base)
                    for t in find_homopolymers(seq, min_len=1))
    assert mine == theirs


def test_find_runs_skips_non_acgt():
    starts, lengths, bases = FIT.find_runs("AAANNNCC")
    assert sorted(zip(starts.tolist(), lengths.tolist(), bases.tolist())) == \
        [(0, 3, "A"), (6, 2, "C")]


def test_find_runs_handles_empty():
    starts, lengths, bases = FIT.find_runs("")
    assert len(starts) == len(lengths) == len(bases) == 0


# --------------------------------------------------------------------------
# fit_from_counts -- the previously-dead path
# --------------------------------------------------------------------------

def test_fit_from_counts_is_laplace_smoothed():
    m = em.E2Homopolymer()
    m.fit_from_counts({("A", 8): (10, 100), ("C", 3): (0, 500)})
    assert m.table[("A", 8)] == pytest.approx(10.5 / 101.0)
    assert m.table[("C", 3)] == pytest.approx(0.5 / 501.0)
    assert m.table[("C", 3)] > 0, "a zero-count cell must not become impossible"


def test_fitted_table_overrides_the_hand_set_exponential():
    m = em.E2Homopolymer()
    hand = m.tract_rate("A", 12)
    m.fit_from_counts({("A", 12): (1, 1000)})
    assert m.tract_rate("A", 12) != pytest.approx(hand)
    assert m.tract_rate("A", 12) == pytest.approx(1.5 / 1001.0)


def test_uncovered_cells_still_fall_back_to_the_parametric_form():
    m = em.E2Homopolymer()
    m.fit_from_counts({("A", 8): (5, 100)})
    expected = min(m.cap, m.base_rate * math.exp(m.growth * max(0, 20 - m.knee)))
    assert m.tract_rate("T", 20) == pytest.approx(expected)


# --------------------------------------------------------------------------
# parametric refit
# --------------------------------------------------------------------------

def test_parametric_refit_recovers_an_injected_exponential():
    # Stop below L=14, where p_true saturates against its 0.5 cap. Saturated
    # cells are flat, not exponential, and including them biases growth down and
    # base_rate up -- a limitation of the parametric form, not of the fit.
    table, counts = {}, {}
    for L in range(2, 14):
        for b in BASES:
            table[(b, L)] = p_true(L)
            counts[(b, L)] = (0, 1000)
    par = FIT.fit_parametric(table, counts)
    assert par is not None
    # knee and base_rate are not separately identifiable, so check the curve
    for L in (6, 9, 12):
        got = par["base_rate"] * math.exp(par["growth"] * max(0, L - par["knee"]))
        assert got == pytest.approx(p_true(L), rel=0.35), f"L={L}"


def test_extrapolated_rate_is_always_clamped_to_the_cap():
    """The refit curve keeps growing past the fitted range and will exceed 1 for
    a long enough tract; tract_rate must never hand the pair-HMM a probability
    above the cap."""
    m = em.E2Homopolymer(base_rate=0.06, growth=0.35, knee=6, cap=0.3)
    for L in range(1, 60):
        assert 0.0 < m.tract_rate("A", L) <= m.cap


def test_parametric_refit_declines_when_there_is_too_little_to_fit():
    assert FIT.fit_parametric({("A", 3): 0.01}, {("A", 3): (1, 100)}) is None


# --------------------------------------------------------------------------
# JSON round trip
# --------------------------------------------------------------------------

def test_e2_from_fit_restores_table_and_parametric(tmp_path):
    path = tmp_path / "e2.json"
    path.write_text(json.dumps({
        "fit_chroms": ["chr21"],
        "parametric": {"base_rate": 0.05, "growth": 0.3, "knee": 7, "cap": 0.4},
        "table": [{"base": "A", "tract_len": 9, "p_indel": 0.077,
                   "n_indel": 7, "n_obs": 90}]}))
    m = em.e2_from_fit(str(path))
    assert m.table[("A", 9)] == pytest.approx(0.077)
    assert m.tract_rate("A", 9) == pytest.approx(0.077)
    assert (m.base_rate, m.growth, m.knee, m.cap) == (0.05, 0.3, 7, 0.4)
    assert "fitted" in m.name, "provenance must survive into the model name"


def test_e2_from_fit_replaces_the_tail_not_just_the_table(tmp_path):
    """A cell outside the table must use the *fitted* fallback. Loading only the
    table would leave long tracts -- where it matters most -- hand-set."""
    path = tmp_path / "e2.json"
    path.write_text(json.dumps({
        "parametric": {"base_rate": 0.05, "growth": 0.3, "knee": 7, "cap": 0.4},
        "table": [{"base": "A", "tract_len": 9, "p_indel": 0.077}]}))
    m = em.e2_from_fit(str(path))
    hand = em.E2Homopolymer()
    assert m.tract_rate("T", 18) != pytest.approx(hand.tract_rate("T", 18))
    assert m.tract_rate("T", 18) == pytest.approx(
        min(0.4, 0.05 * math.exp(0.3 * (18 - 7))))


def test_e2_from_fit_tolerates_a_missing_parametric_block(tmp_path):
    path = tmp_path / "e2.json"
    path.write_text(json.dumps({"parametric": None,
                                "table": [{"base": "A", "tract_len": 5,
                                           "p_indel": 0.02}]}))
    m = em.e2_from_fit(str(path))
    hand = em.E2Homopolymer()
    assert (m.base_rate, m.growth, m.knee) == (hand.base_rate, hand.growth, hand.knee)


# --------------------------------------------------------------------------
# end to end: does the fit recover a rate we injected?
# --------------------------------------------------------------------------

def _fixture(tmp_path, lens=(3, 6, 9, 12), per_cell=3, reads=50, flank=25,
             gap=90, seed=5):
    """Reference whose only homopolymers are the ones we inject, plus reads
    carrying indels at exactly the injected per-tract rate."""
    pysam = pytest.importorskip("pysam")
    rng = random.Random(seed)
    seq, tracts = [], []

    def bg(n):
        for _ in range(n):
            seq.append(rng.choice([b for b in BASES if not seq or b != seq[-1]]))

    bg(flank + 5)
    cells = [(b, L) for L in lens for b in BASES for _ in range(per_cell)]
    rng.shuffle(cells)
    for base, L in cells:
        bg(gap)
        if seq[-1] == base:
            seq[-1] = rng.choice([b for b in BASES if b != base])
        s = len(seq)
        seq.extend([base] * L)
        bg(1)
        if seq[-1] == base:
            seq[-1] = rng.choice([b for b in BASES if b != base])
        tracts.append((s, L, base))
    bg(flank + 5)
    seq = "".join(seq)

    fa = str(tmp_path / "ref.fa")
    with open(fa, "w") as fh:
        fh.write(">chrFIT\n")
        for i in range(0, len(seq), 60):
            fh.write(seq[i:i + 60] + "\n")
    pysam.faidx(fa)

    recs = []
    for s, L, base in tracts:
        for r in range(reads):
            d = 0
            if rng.random() < p_true(L):
                d = rng.choice([-2, -1, 1]) if L > 2 else rng.choice([-1, 1])
                d = max(d, 1 - L)
            qseq = seq[s - flank:s] + base * (L + d) + seq[s + L:s + L + flank]
            if d < 0:
                cig = [(0, flank + L + d), (2, -d), (0, flank)]
            elif d > 0:
                cig = [(0, flank + L), (1, d), (0, flank)]
            else:
                cig = [(0, 2 * flank + L)]
            recs.append((s - flank, qseq, cig, f"r{s}_{r}"))
    recs.sort(key=lambda t: t[0])

    bam = str(tmp_path / "reads.bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chrFIT", "LN": len(seq)}]}
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        for pos, qseq, cig, name in recs:
            a = pysam.AlignedSegment()
            a.query_name, a.flag, a.reference_id = name, 0, 0
            a.reference_start, a.mapping_quality = pos, 60
            a.cigartuples = cig
            a.query_sequence = qseq
            a.query_qualities = pysam.qualitystring_to_array("I" * len(qseq))
            out.write(a)
    pysam.index(bam)
    return fa, bam


def test_fit_recovers_the_injected_indel_rate(tmp_path):
    pytest.importorskip("pysam")
    fa, bam = _fixture(tmp_path)
    counts = FIT.collect_counts(fa, bam, ["chrFIT"], min_len=2, max_len=12,
                                pad=3, min_mapq=20, max_obs_per_cell=100_000,
                                max_reads_per_tract=100, quiet=True)
    m = em.E2Homopolymer()
    m.fit_from_counts(counts)
    for L in (3, 6, 9, 12):
        got = np.mean([m.table[(b, L)] for b in BASES if (b, L) in m.table])
        assert got == pytest.approx(p_true(L), abs=0.035), \
            f"L={L}: fitted {got:.4f} vs injected {p_true(L):.4f}"


def test_reads_that_do_not_anchor_both_flanks_are_not_counted(tmp_path):
    """A read starting inside a long tract shows a short run for reasons that
    have nothing to do with basecaller error."""
    pysam = pytest.importorskip("pysam")
    ref = "CGTCGTCGTC" + "A" * 12 + "GTCGTCGTCG"
    bam = str(tmp_path / "clip.bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "c", "LN": len(ref)}]}
    with pysam.AlignmentFile(bam, "wb", header=header) as out:
        a = pysam.AlignedSegment()
        a.query_name, a.flag, a.reference_id = "mid", 0, 0
        a.reference_start, a.mapping_quality = 15, 60      # starts inside the run
        a.cigartuples = [(0, len(ref) - 15)]
        a.query_sequence = ref[15:]
        a.query_qualities = pysam.qualitystring_to_array("I" * (len(ref) - 15))
        out.write(a)
    pysam.index(bam)
    with pysam.AlignmentFile(bam) as fh:
        aln = next(iter(fh.fetch("c")))
    assert FIT.observed_tract_len(aln, 10, 22, "A", pad=3) is None
