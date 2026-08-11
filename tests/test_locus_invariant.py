"""Every locus record must contain its own reference tract.

window[start:end] == base * (end - start), for artifact, genuine and control
alike. ANALYSIS.md F2 (P0-1): the control class violated this at 78% of loci
and its row of Table III measured hypothesis-set misspecification, not tract
ambiguity.
"""
import os
import random
import subprocess
import sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from pcana.tracts import find_clean_controls, find_homopolymers


def _high_complexity(n, seed=7, max_run=3):
    rng = random.Random(seed)
    out = []
    for _ in range(n):
        while True:
            b = rng.choice("ACGT")
            if len(out) >= max_run and all(x == b for x in out[-max_run:]):
                continue
            out.append(b)
            break
    return "".join(out)


def test_clean_controls_are_real_homopolymers():
    seq = _high_complexity(20_000)
    controls = find_clean_controls(seq, "chrT", stride=200)
    assert controls, "no controls found in 20 kb of high-complexity sequence"
    for ct in controls:
        assert seq[ct.start : ct.end] == ct.base * ct.length
        assert 2 <= ct.length <= 3
        assert ct.kind == "clean_control"


def test_clean_control_windows_stay_high_complexity():
    """The +/- flank build_loci adds must not reach into a long run."""
    seq = _high_complexity(20_000)
    for ct in find_clean_controls(seq, "chrT", stride=200):
        w = seq[max(0, ct.start - 25) : ct.end + 25]
        assert max(r.length for r in find_homopolymers(w, min_len=1)) <= 3


def test_clean_controls_reject_low_complexity_windows():
    seq = _high_complexity(600)
    seq = seq[:300] + "A" * 12 + seq[312:]
    assert not [c for c in find_clean_controls(seq, "chrT", window=60, stride=1)
                if c.start <= 311 and c.end >= 300], \
        "a window containing a 12 bp run was accepted as a control"


def test_build_loci_asserts_the_invariant_for_every_class():
    pytest.importorskip("pysam")
    r = subprocess.run(
        [sys.executable, os.path.join(ROOT, "scripts", "check_locus_invariant.py")],
        capture_output=True, text=True, timeout=1800)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "status: PASS" in r.stdout
