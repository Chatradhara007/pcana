"""Prior sensitivity sweep (scripts/06_prior_sweep.py).

The sweep exists to show how much of Table III is the data and how much is the
prior. Two things must hold for it to mean anything: the pre-registered point
must be located and flagged exactly once, and "this axis does nothing" must be a
measurement rather than an artifact of how the sweep caches work.
"""
import importlib.util
import os
import sys

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from pcana import emissions as em
from pcana.posterior import ReadSegment, locus_posterior, genotype_posterior


def _mod():
    path = os.path.join(ROOT, "scripts", "06_prior_sweep.py")
    spec = importlib.util.spec_from_file_location("_prior_sweep", path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


SW = _mod()


# --------------------------------------------------------------------------
# the pre-registered point
# --------------------------------------------------------------------------

def test_prereg_point_matches_the_frozen_lock_file():
    """PREREGISTRATION.md is the record; PREREG is a copy of it. If they drift,
    the sweep flags the wrong cell as pre-registered."""
    text = open(os.path.join(ROOT, "PREREGISTRATION.md")).read()
    assert "indel_rate=0.0" in text
    assert "allele_prior=0.02" in text
    assert "delta_range=±3" in text or "delta_range=+/-3" in text
    assert "VAF floor=0.10" in text
    assert "max_depth=60" in text
    assert SW.PREREG == {"indel_rate": 0.0, "allele_prior": 0.02, "delta": 3,
                         "vaf_floor": 0.10, "max_depth": 60}


def test_exactly_one_config_is_flagged_pre_registered():
    cfgs = SW.build_configs(SW.AXES, SW.PREREG)
    assert sum(SW.is_prereg(c) for c in cfgs) == 1


def test_every_axis_sweeps_through_the_pre_registered_value():
    """An axis that skips the baseline cannot show sensitivity *around* it."""
    for name, values in SW.AXES.items():
        assert SW.PREREG[name] in values, f"{name} does not include its prereg value"


def test_full_grid_also_contains_the_pre_registered_point_once():
    cfgs = SW.build_configs(SW.AXES, SW.PREREG, grid=True)
    assert sum(SW.is_prereg(c) for c in cfgs) == 1
    assert len(cfgs) == np.prod([len(v) for v in SW.AXES.values()])


# --------------------------------------------------------------------------
# VAF grid construction
# --------------------------------------------------------------------------

def test_prereg_vaf_floor_reproduces_the_default_grid_exactly():
    """The pre-registered cell must not be perturbed by how the sweep builds
    grids for the other cells."""
    assert list(SW.vaf_grid(0.10)) == list(SW.DEFAULT_VAF_GRID)


@pytest.mark.parametrize("floor", [0.02, 0.05, 0.10, 0.20, 0.30])
def test_vaf_grid_is_floored_and_includes_the_floor(floor):
    g = SW.vaf_grid(floor)
    assert g.min() == pytest.approx(floor)
    assert list(g) == sorted(g)
    assert g.max() == 1.0


# --------------------------------------------------------------------------
# caching must not manufacture the inertness it reports
# --------------------------------------------------------------------------

def test_group_key_separates_every_parameter_locus_posterior_reads():
    """indel_rate must stay in the key even though it is expected to be inert in
    diploid mode. Sharing likelihoods across it would make find_inert_axes
    report an inertness the sweep had imposed on itself."""
    base = dict(SW.PREREG)
    for name in ("delta", "max_depth", "indel_rate"):
        other = dict(base)
        other[name] = {"delta": 5, "max_depth": 10, "indel_rate": 0.05}[name]
        assert SW.group_key(base) != SW.group_key(other), \
            f"{name} shares a likelihood group with its baseline"


def test_configs_sharing_a_group_differ_only_in_genotype_stage_params():
    groups = {}
    for c in SW.build_configs(SW.AXES, SW.PREREG):
        groups.setdefault(SW.group_key(c), []).append(c)
    for cfgs in groups.values():
        for name in ("delta", "max_depth", "indel_rate"):
            assert len({c[name] for c in cfgs}) == 1


def test_indel_rate_really_is_inert_in_diploid_mode():
    """The docstring's claim, checked against the library rather than assumed:
    genotype_posterior rebuilds from lp.read_ll/ks/k_ref, none of which carry
    the indel prior."""
    rng = np.random.default_rng(0)
    window = "ACGTACGTAC" + "A" * 10 + "GTCAGTCAGT"
    reads = [ReadSegment(window, np.full(len(window), 25.0)) for _ in range(6)]
    rhos = set()
    for ir in (0.0, 1e-3, 1e-2, 0.05, 0.2):
        lp = locus_posterior(window, 10, 20, "A", reads, em.E2Homopolymer(),
                             delta_range=range(-3, 4), indel_rate=ir)
        rhos.add(round(genotype_posterior(lp, allele_prior=0.02).rho, 12))
    assert len(rhos) == 1, f"indel_rate moved diploid rho: {rhos}"


# --------------------------------------------------------------------------
# inert vs undetermined
# --------------------------------------------------------------------------

def _row(axis, meds):
    return {"axis": axis, "median_rho": dict(zip(("artifact", "genuine", "control"),
                                                 meds))}


def test_axis_with_no_surviving_loci_is_undetermined_not_inert():
    """All-null medians compare equal with no evidence behind them. Reporting
    that as robustness would let an empty run masquerade as a finding."""
    rows = [_row("delta", (None, None, None)) for _ in range(4)]
    inert, undetermined = SW.find_inert_axes(rows)
    assert inert == [] and undetermined == ["delta"]


def test_identical_medians_across_values_are_reported_inert():
    rows = [_row("indel_rate", (0.01, 0.02, 0.03)) for _ in range(4)]
    inert, undetermined = SW.find_inert_axes(rows)
    assert inert == ["indel_rate"] and undetermined == []


def test_a_moving_axis_is_neither_inert_nor_undetermined():
    rows = [_row("vaf_floor", (0.01 * i, 0.02, 0.03)) for i in range(1, 5)]
    assert SW.find_inert_axes(rows) == ([], [])


def test_partially_populated_axis_is_measured_not_skipped():
    """One value yielding loci and another not is a real difference, not an
    undetermined axis."""
    rows = [_row("max_depth", (None, None, None)),
            _row("max_depth", (0.01, 0.02, 0.03))]
    inert, undetermined = SW.find_inert_axes(rows)
    assert inert == [] and undetermined == []
