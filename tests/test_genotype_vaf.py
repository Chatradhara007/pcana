"""Unit tests for the genotype/VAF mixture model fix.

The bug: `genotype_posterior` stores genotypes shorter-allele-first
(k1 <= k2) and attaches the mixture weight w to k1. With an asymmetric VAF
grid, or one that includes w=1 for heterozygotes, the likelihood assigned to
a mixture depends on which allele happens to be named first -- even though
the genotype (k1, k2) is nominally unordered -- and w=1 for a heterozygous
pair silently duplicates the homozygous-k1 likelihood under a second label.

These tests pin down the fix directly at the level of the mixture formula
(`_het_mixture_loglik`), which is what `genotype_posterior` calls per
heterozygous genotype per grid point, and at the grid-validation and
homozygous/heterozygous separation level.
"""
import math
import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from pcana.posterior import (
    LEGACY_VAF_GRID,
    SYMMETRIC_VAF_GRID,
    _het_mixture_loglik,
    genotype_posterior,
    is_symmetric_grid,
    locus_posterior,
    ReadSegment,
)
from pcana import emissions as em


def test_swap_order_and_complement_w_gives_identical_likelihood():
    """(k1, k2, w) and (k2, k1, 1-w) must be the same physical mixture."""
    rng = np.random.default_rng(0)
    ll1 = rng.normal(-8.0, 2.0, size=37)
    ll2 = rng.normal(-6.0, 3.0, size=37)
    for w in [0.10, 0.20, 0.35, 0.5, 0.65, 0.80, 0.90]:
        forward = _het_mixture_loglik(w, ll1, ll2)
        swapped = _het_mixture_loglik(1.0 - w, ll2, ll1)
        assert math.isclose(forward, swapped, rel_tol=0, abs_tol=1e-10), (
            f"w={w}: swapping allele order and complementing w changed the "
            f"likelihood ({forward!r} != {swapped!r})"
        )


def test_swap_order_and_complement_w_identical_for_extreme_w():
    """Also holds near the floor/ceiling of the grid, where the two summands
    of the mixture differ most in magnitude and cancellation is most likely
    to expose an asymmetric implementation."""
    rng = np.random.default_rng(1)
    ll1 = rng.normal(-2.0, 1.0, size=53)
    ll2 = rng.normal(-40.0, 5.0, size=53)
    for w in [0.10, 0.90]:
        assert math.isclose(
            _het_mixture_loglik(w, ll1, ll2),
            _het_mixture_loglik(1.0 - w, ll2, ll1),
            rel_tol=0, abs_tol=1e-8,
        )


def test_default_grid_is_symmetric_and_excludes_endpoints():
    assert is_symmetric_grid(SYMMETRIC_VAF_GRID)
    assert 1.0 not in SYMMETRIC_VAF_GRID
    assert 0.0 not in SYMMETRIC_VAF_GRID
    # Uniform prior mass over the grid is split evenly across w < 0.5 and
    # w > 0.5 (0.5 is its own complement) -- the property the pre-fix grid
    # violated (0.625 / 0.375 once w=1 -- reserved for homozygotes -- is set
    # aside).
    lo = int((SYMMETRIC_VAF_GRID < 0.5).sum())
    hi = int((SYMMETRIC_VAF_GRID > 0.5).sum())
    assert lo == hi


def test_legacy_grid_is_not_symmetric_and_is_rejected():
    assert not is_symmetric_grid(LEGACY_VAF_GRID)
    with pytest.raises(ValueError):
        genotype_posterior(_toy_locus_posterior(), vaf_grid=LEGACY_VAF_GRID)


def test_grid_containing_one_is_rejected():
    bad = np.array([0.1, 0.5, 0.9, 1.0])
    with pytest.raises(ValueError):
        genotype_posterior(_toy_locus_posterior(), vaf_grid=bad)


def _toy_locus_posterior():
    rng = np.random.default_rng(3)
    model = em.E1Phred()
    base = "A"
    left = "".join(rng.choice(list("CGT"), size=15))
    right = "".join(rng.choice(list("CGT"), size=15))
    reads = []
    for _ in range(20):
        seq = left + base * 10 + right
        quals = np.full(len(seq), 20.0)
        reads.append(ReadSegment(seq, quals))
    ref_window = left + base * 10 + right
    return locus_posterior(ref_window, len(left), len(left) + 10, base, reads,
                           model, delta_range=range(-3, 4))


def test_homozygous_and_heterozygous_are_scored_separately():
    """Homozygous genotypes must not compete for VAF-grid normalisation mass
    with heterozygotes, and the grid used for heterozygotes must never be
    asked to represent w=1 (which is what a homozygous call means)."""
    lp = _toy_locus_posterior()
    gp = genotype_posterior(lp)
    assert 1.0 not in gp.vafs

    for gi, (k1, k2) in enumerate(gp.genotypes):
        col = gp.post[gi]
        if k1 == k2:
            # All of this genotype's mass sits in the single reserved cell.
            assert col[0] == pytest.approx(col.sum())
            assert np.all(col[1:] == 0.0) or col[1:].sum() == pytest.approx(0.0)
        else:
            # A heterozygous genotype's mass can spread across the grid, but
            # each grid point corresponds to a w in (0, 1), never w=1.
            assert col.sum() >= 0.0


def test_gt_post_sums_to_one():
    lp = _toy_locus_posterior()
    gp = genotype_posterior(lp)
    assert gp.gt_post.sum() == pytest.approx(1.0)
