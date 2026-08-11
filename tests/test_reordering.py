"""Corollary 1 wiring in scripts/04_analyze_loci.py.

`reordering_fraction` upper-bounds how many candidate pairs marginalisation
could possibly reorder. It needs a MAP presentation score per locus, which the
pipeline does not have -- rho is measured on tract posteriors and the scores are
a separate BigMHC candidate distribution with no join between them -- so scores
are drawn from the supplied distribution and paired with loci at random, over
many draws. These tests cover the file parsing (where a silently mis-read column
would move the headline number invisibly) and the draw machinery.
"""
import importlib.util
import json
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from pcana.posterior import reordering_fraction


def _mod():
    path = os.path.join(ROOT, "scripts", "04_analyze_loci.py")
    spec = importlib.util.spec_from_file_location("_analyze_loci", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


A4 = _mod()
SCORES = np.round(np.random.default_rng(0).beta(1.4, 6.0, 50), 5)


# --------------------------------------------------------------------------
# score file parsing
# --------------------------------------------------------------------------

def _write(tmp_path, name, text):
    p = tmp_path / name
    p.write_text(text)
    return str(p)


@pytest.mark.parametrize("name,build", [
    ("s.txt", lambda s: "\n".join(map(str, s))),
    ("s.txt", lambda s: "# BigMHC v1.0\n" + "\n".join(map(str, s)) + "\n"),
    ("s.csv", lambda s: "pep,mhc,bigmhc_el\n" +
     "\n".join(f"PEP{i},HLA-A*02:01,{v}" for i, v in enumerate(s))),
    ("s.tsv", lambda s: "\n".join(f"PEP{i}\t{v}" for i, v in enumerate(s))),
    ("s.csv", lambda s: "\n".join(f"{i},{v}" for i, v in enumerate(s))),
])
def test_parses_delimited_and_plain_score_files(tmp_path, name, build):
    path = _write(tmp_path, name, build(SCORES))
    got, src = A4.load_score_dist(path)
    assert np.allclose(np.sort(got), np.sort(SCORES)), src
    assert len(got) == len(SCORES), f"{src} dropped or gained rows"


def test_headerless_row_with_a_text_column_is_not_eaten_as_a_header(tmp_path):
    """A row like 'PEP0<tab>0.12' is data, not a header: it has a numeric cell.
    Treating it as a header silently drops one score."""
    path = _write(tmp_path, "s.tsv",
                  "\n".join(f"PEP{i}\t{v}" for i, v in enumerate(SCORES)))
    got, _ = A4.load_score_dist(path)
    assert len(got) == len(SCORES)


def test_parses_json_shapes(tmp_path):
    s = [float(v) for v in SCORES]
    shapes = {
        "list.json": s,
        "obj.json": {"peptides": ["P"] * len(s), "bigmhc": s},
        "recs.json": [{"pep": "P", "score": v} for v in s],
    }
    for name, obj in shapes.items():
        path = _write(tmp_path, name, json.dumps(obj))
        got, src = A4.load_score_dist(path)
        assert np.allclose(np.sort(got), np.sort(SCORES)), src


def test_named_score_column_beats_position(tmp_path):
    """The score column must be found by name even when a later numeric column
    would win the positional fallback."""
    path = _write(tmp_path, "s.csv", "pep,bigmhc_el,rank\n" +
                  "\n".join(f"PEP{i},{v},{i}" for i, v in enumerate(SCORES)))
    got, src = A4.load_score_dist(path)
    assert "bigmhc_el" in src
    assert np.allclose(np.sort(got), np.sort(SCORES))


@pytest.mark.parametrize("name,text,msg", [
    ("empty.txt", "", "empty"),
    ("words.txt", "alpha\nbeta\n", "one score per line"),
    ("cols.csv", "a,b\nx,y\n", "no numeric column"),
])
def test_unparseable_score_files_fail_loudly(tmp_path, name, text, msg):
    with pytest.raises(SystemExit, match=msg):
        A4.load_score_dist(_write(tmp_path, name, text))


# --------------------------------------------------------------------------
# the reordering analysis
# --------------------------------------------------------------------------

def test_reordering_fraction_is_zero_when_rho_is_zero():
    """Proposition 1: with no residual mass nothing can be reordered."""
    s = np.linspace(0, 1, 40)
    assert reordering_fraction(s, np.zeros(40)) == 0.0


def test_reordering_fraction_is_one_when_rho_swamps_the_score_range():
    s = np.linspace(0, 1, 30)
    assert reordering_fraction(s, np.ones(30)) == 1.0


def test_analysis_reports_a_spread_over_draws():
    rho_sets = {"artifact": list(np.random.default_rng(1).beta(1, 30, 40))}
    res = A4.reordering_analysis(rho_sets, SCORES, n_draw=50, seed=1)["artifact"]
    assert res["n_loci"] == 40 and res["n_draw"] == 50
    assert 0.0 <= res["p5"] <= res["median"] <= res["p95"] <= 1.0
    assert res["min"] <= res["p5"] and res["p95"] <= res["max"]


def test_sampling_falls_back_to_replacement_when_scores_run_short():
    rho_sets = {"big": list(np.random.default_rng(2).beta(1, 30, 80))}
    short = A4.reordering_analysis(rho_sets, SCORES[:10], n_draw=30, seed=1)
    ample = A4.reordering_analysis(rho_sets, np.tile(SCORES, 4), n_draw=30, seed=1)
    assert short["big"]["with_replacement"] is True
    assert ample["big"]["with_replacement"] is False


def test_analysis_is_deterministic_under_seed():
    rho_sets = {"a": list(np.random.default_rng(3).beta(1, 30, 30))}
    kw = dict(scores=SCORES, n_draw=40, seed=7)
    assert (A4.reordering_analysis(rho_sets, **kw) ==
            A4.reordering_analysis(rho_sets, **kw))


def test_analysis_skips_sets_too_small_to_form_a_pair():
    res = A4.reordering_analysis({"one": [0.1], "none": []}, SCORES,
                                 n_draw=5, seed=1)
    assert res == {}
