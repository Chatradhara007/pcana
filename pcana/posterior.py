"""The core of Stage 2: an exactly computable alignment posterior.

DESIGN NOTE -- why this is not beam search over a variation graph.

The paper defines rho = 1 - p(pi* | R) where pi ranges over alignment paths.
Taken literally that quantity is degenerate: the number of paths through the
HMM lattice is exponential in read length, every individual path carries
vanishing probability, and so p(pi*|R) ~ 0 and rho ~ 1 at every locus,
ambiguous or not. Table III would be uninformative by construction.

What actually matters is not the path but its image under T (Eq. 1): the
peptide, and upstream of that, the *net indel content* in the tract. Paths that
differ only in where inside a homopolymer the aligner placed the gap are the
same hypothesis. So the object to put a posterior over is the equivalence class
-- here, the true tract length k -- and rho becomes

    rho = 1 - max_k P(k | R).

This is (a) the quantity Proposition 3 actually needs, (b) exactly computable
by a forward pass per hypothesis, with no beam truncation and therefore no
Proposition 4 bias, and (c) about two orders of magnitude less engineering than
a graph aligner. Marginalisation over k is Eq. (4) with the path sum collapsed
onto its sufficient statistic.

If Stage 2 succeeds you can reintroduce the graph. If it fails, you saved
yourself six months.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Callable, Dict, List, Sequence

import numpy as np

from .pairhmm import forward_loglik


@dataclass
class ReadSegment:
    seq: str
    quals: np.ndarray
    name: str = ""


@dataclass
class LocusPosterior:
    tract_key: str
    k_ref: int
    ks: np.ndarray                 # hypothesised tract lengths
    logliks: np.ndarray            # summed log P(reads | ref_k)
    post: np.ndarray               # normalised posterior over ks
    n_reads: int
    kind: str = "homopolymer"
    truth_k: int | None = None
    read_ll: np.ndarray = None     # (n_reads, n_hypotheses) log P(read_r | ref_k)

    @property
    def k_map(self) -> int:
        return int(self.ks[int(np.argmax(self.post))])

    @property
    def rho(self) -> float:
        """Posterior residual mass: 1 - P(MAP hypothesis)."""
        return float(1.0 - self.post.max())

    @property
    def entropy(self) -> float:
        p = self.post[self.post > 0]
        return float(-(p * np.log(p)).sum())

    @property
    def frame_uncertainty(self) -> float:
        """Mass on hypotheses whose frame differs from the MAP hypothesis.
        This is the frame-relevant slice of rho, and the more direct predictor
        of whether the instantiated peptide is at risk."""
        dk = (self.ks - self.k_map) % 3
        return float(self.post[dk != 0].sum())

    def marginal_score(self, f: Callable[[int], float]) -> float:
        """Eq. (4): E_k[ f(peptide(k)) ]. Plug in BigMHC at Stage 3."""
        return float(sum(p * f(int(k)) for p, k in zip(self.post, self.ks)))

    def map_score(self, f: Callable[[int], float]) -> float:
        return float(f(self.k_map))


def build_hypotheses(ref_window: str, tract_start: int, tract_end: int,
                     base: str, delta_range: Sequence[int]) -> Dict[int, str]:
    """Reference windows in which the tract is lengthened/shortened by delta.

    Everything outside the tract is held fixed, so the likelihood ratio isolates
    the tract-length question.
    """
    left = ref_window[:tract_start]
    right = ref_window[tract_end:]
    k_ref = tract_end - tract_start
    out = {}
    for d in delta_range:
        k = k_ref + d
        if k < 1:
            continue
        out[k] = left + base * k + right
    return out


def _log_prior(ks: np.ndarray, k_ref: int, indel_rate: float) -> np.ndarray:
    """Weak prior over true tract length. Flat prior is the honest default for
    the artifact-vs-genuine contrast; a mild penalty on |k - k_ref| encodes the
    somatic indel rate. Sweep `indel_rate` in the sensitivity analysis --
    a strong prior suppresses rho everywhere and will mask a real effect."""
    if indel_rate <= 0:
        return np.zeros(len(ks))
    d = np.abs(ks - k_ref)
    lp = np.where(d == 0, math.log(1.0 - indel_rate), math.log(indel_rate / 2.0) - 0.7 * (d - 1))
    return lp


def locus_posterior(ref_window: str, tract_start: int, tract_end: int, base: str,
                    reads: List[ReadSegment], model, tract_key: str = "",
                    delta_range: Sequence[int] = range(-4, 5),
                    indel_rate: float = 0.0, kind: str = "homopolymer",
                    truth_k: int | None = None) -> LocusPosterior:
    """Exact posterior over true tract length given the read pileup."""
    k_ref = tract_end - tract_start
    hyps = build_hypotheses(ref_window, tract_start, tract_end, base, delta_range)
    ks = np.array(sorted(hyps))
    read_ll = np.zeros((len(reads), len(ks)))
    for a, k in enumerate(ks):
        ref_k = hyps[int(k)]
        for b, r in enumerate(reads):
            read_ll[b, a] = forward_loglik(ref_k, r.seq, r.quals, model)
    ll = read_ll.sum(axis=0) if len(reads) else np.zeros(len(ks))

    logpost = ll + _log_prior(ks, k_ref, indel_rate)
    logpost -= logpost.max()
    post = np.exp(logpost)
    post /= post.sum()
    return LocusPosterior(tract_key or f"tract:{tract_start}-{tract_end}",
                          k_ref, ks, ll, post, len(reads), kind, truth_k,
                          read_ll=read_ll)


@dataclass
class GenotypePosterior:
    """Posterior over *genotypes*, not single haplotypes.

    Why this exists. The haploid posterior above multiplies independent
    per-read likelihoods, so with 15-30x coverage and a per-read homopolymer
    error rate of a few percent it saturates: rho is numerically zero at every
    locus, artifact or not, and Proposition 3's precondition fails trivially.
    That is a property of the *model*, not of the data.

    A tumour pileup is not one haplotype. It is a mixture: two germline alleles,
    a subclonal somatic allele at some VAF, and normal contamination. Where a
    long homopolymer carries a real somatic indel at low VAF, the mixture
    weight is exactly what is uncertain, and that uncertainty is the thing that
    propagates into reading frame. Model the mixture and rho becomes a
    meaningful quantity; model a single haplotype and it does not.
    """

    tract_key: str
    k_ref: int
    genotypes: list           # list of (k1, k2)
    vafs: np.ndarray
    post: np.ndarray          # (n_genotypes, n_vafs)
    n_reads: int
    kind: str = "homopolymer"
    truth: tuple | None = None

    @property
    def gt_post(self) -> np.ndarray:
        return self.post.sum(axis=1)

    @property
    def gt_map(self):
        return self.genotypes[int(np.argmax(self.gt_post))]

    @property
    def rho(self) -> float:
        return float(1.0 - self.gt_post.max())

    @property
    def frame_uncertainty(self) -> float:
        """Mass on genotypes implying a different frame from the MAP genotype.
        This is the decision-relevant residual: a peptide only changes when the
        frame does."""
        k1, k2 = self.gt_map
        def frame(g):
            return tuple(sorted(((g[0] - self.k_ref) % 3, (g[1] - self.k_ref) % 3)))
        fmap = frame((k1, k2))
        return float(sum(p for g, p in zip(self.genotypes, self.gt_post)
                         if frame(g) != fmap))

    def marginal_score(self, f: Callable[[int], float]) -> float:
        """Eq. (4) over genotypes: a locus scores by its best-presenting allele."""
        tot = 0.0
        for g, p in zip(self.genotypes, self.gt_post):
            tot += p * max(f(int(g[0])), f(int(g[1])))
        return float(tot)


#: Closed under w <-> 1-w: every heterozygous mixture representable with the
#: alleles named in one order is representable with them named in the other,
#: so the arbitrary k1 <= k2 storage convention (see module docstring) cannot
#: bias the posterior toward "shorter allele is the minority/majority".
#: Floored at 0.10 -- below that a het hypothesis is numerically
#: indistinguishable from hom-ref and mass spreads across labels that mean
#: the same thing, inflating rho via label degeneracy rather than genuine
#: ambiguity. Deliberately excludes 1.0: see genotype_posterior docstring.
SYMMETRIC_VAF_GRID = np.array([0.10, 0.20, 0.30, 0.40, 0.50,
                               0.60, 0.70, 0.80, 0.90])

#: Pre-fix grid, asymmetric under w <-> 1-w (0.625/0.375 prior split) and
#: mixing the hom w=1 cell into the same grid as heterozygotes. Kept only so
#: legacy numbers can be reproduced on demand; never the default.
LEGACY_VAF_GRID = np.array([0.10, 0.20, 0.30, 0.40, 0.50, 0.65, 0.85, 1.0])


def is_symmetric_grid(grid, tol: float = 1e-9) -> bool:
    """True if `grid` is closed under w <-> 1-w (and contains no 1.0/0.0)."""
    g = np.asarray(sorted(float(x) for x in grid))
    if np.any(g <= 0.0) or np.any(g >= 1.0):
        return False
    comp = np.sort(1.0 - g)
    return g.shape == comp.shape and np.allclose(g, comp, atol=tol)


def _het_mixture_loglik(w: float, ll1: np.ndarray, ll2: np.ndarray) -> float:
    """log P(reads | allele1, allele2, w) = sum_r log[w P(r|1) + (1-w) P(r|2)].

    Symmetric by construction: _het_mixture_loglik(w, ll1, ll2) ==
    _het_mixture_loglik(1-w, ll2, ll1) for any w, ll1, ll2, since swapping the
    argument order swaps exactly which array is weighted by which factor.
    """
    a = math.log(w) + ll1
    b = math.log(1.0 - w) + ll2
    mx = np.maximum(a, b)
    return float((mx + np.log(np.exp(a - mx) + np.exp(b - mx))).sum())


def genotype_posterior(lp: LocusPosterior, vaf_grid: Sequence[float] = None,
                       max_alt_delta: int = 3,
                       allele_prior: float = 0.02) -> GenotypePosterior:
    """Mixture posterior built from the cached per-read likelihood matrix.

    Homozygous genotypes (k1 == k2) carry no mixture weight -- there is only
    one allele to read from -- and are scored once at w=1, independent of
    `vaf_grid`.

    Heterozygous genotypes are scored across `vaf_grid`:

        P(reads | k1, k2, w) = prod_r [ w P(r|k1) + (1-w) P(r|k2) ]

    `vaf_grid` must be closed under w <-> 1-w and must NOT contain 1.0.
    Genotypes are stored shorter-allele-first (k1 <= k2), so w always
    attaches to the shorter allele; an asymmetric grid (or one padded out to
    1.0) then makes the likelihood depend on that arbitrary storage
    convention, and w=1 for a heterozygous pair is numerically identical to
    the homozygous-k1 likelihood -- scoring it under both labels double-counts
    that hypothesis. Costs nothing extra: the forward passes are already done.
    """
    if vaf_grid is None:
        vaf_grid = SYMMETRIC_VAF_GRID
    vaf_grid = np.asarray(vaf_grid, float)
    if np.any(vaf_grid <= 0.0) or np.any(vaf_grid >= 1.0):
        raise ValueError("vaf_grid must lie strictly inside (0, 1); "
                         "w=1 is reserved for homozygous genotypes")
    if not is_symmetric_grid(vaf_grid):
        raise ValueError("vaf_grid must be closed under w <-> 1-w, e.g. "
                         "SYMMETRIC_VAF_GRID")
    ks = lp.ks
    R = lp.read_ll
    if R is None or R.shape[0] == 0:
        raise ValueError("locus_posterior must be run with reads first")

    genotypes = []
    for i, k1 in enumerate(ks):
        for j, k2 in enumerate(ks):
            if j < i:
                continue
            if abs(int(k1) - lp.k_ref) > max_alt_delta or abs(int(k2) - lp.k_ref) > max_alt_delta:
                continue
            genotypes.append((int(k1), int(k2), i, j))

    n_vaf = len(vaf_grid)
    logpost = np.full((len(genotypes), n_vaf), -np.inf)
    for gi, (k1, k2, i, j) in enumerate(genotypes):
        if i == j:
            # One cell: w=1 is the only value that means anything when the
            # two alleles are identical, so no VAF-grid normalisation
            # applies. Stored in column 0, which no heterozygous genotype
            # uses for w=1 (excluded from vaf_grid by construction above).
            logpost[gi, 0] = float(R[:, i].sum())
        else:
            # VAF prior must integrate to 1 *per genotype*. A homozygous
            # genotype occupies one cell; a heterozygous one occupies n_vaf.
            # Without this normalisation het genotypes collect n_vaf times
            # the prior mass purely by spanning more grid cells, and every
            # clean locus gets a spurious het call. This is a discretisation
            # bug, not a finding.
            lp_vaf = -math.log(n_vaf)
            for vi, w in enumerate(vaf_grid):
                logpost[gi, vi] = _het_mixture_loglik(w, R[:, i], R[:, j]) + lp_vaf

    # Genotype prior on the number of non-reference alleles.
    for gi, (k1, k2, i, j) in enumerate(genotypes):
        n_alt = int(k1 != lp.k_ref) + int(k2 != lp.k_ref)
        logpost[gi, :] += n_alt * math.log(max(allele_prior, 1e-12))

    m = logpost.max()
    post = np.exp(logpost - m)
    post /= post.sum()
    return GenotypePosterior(lp.tract_key, lp.k_ref,
                             [(g[0], g[1]) for g in genotypes], vaf_grid, post,
                             lp.n_reads, lp.kind)


# --- Proposition-level checks, computable directly from the posteriors -------

def reordering_fraction(scores_map: np.ndarray, rhos: np.ndarray) -> float:
    """Corollary 1 diagnostic: the fraction of candidate pairs (a, b) with
    |f*_a - f*_b| < rho_a + rho_b. This upper-bounds the maximum achievable
    change in any ranking metric and can be computed before Stage 3 exists.
    If it is ~0 your method cannot move precision@20 no matter how good it is."""
    s = np.asarray(scores_map, float)
    r = np.asarray(rhos, float)
    d = np.abs(s[:, None] - s[None, :])
    thr = r[:, None] + r[None, :]
    iu = np.triu_indices(len(s), k=1)
    return float((d[iu] < thr[iu]).mean())


def proposition1_gap(lp: LocusPosterior, f: Callable[[int], float]) -> Dict[str, float]:
    """Empirical check that |s - s_MAP| <= rho holds for a given f."""
    s = lp.marginal_score(f)
    s_map = lp.map_score(f)
    return {"s": s, "s_map": s_map, "gap": abs(s - s_map), "rho": lp.rho,
            "bound_holds": abs(s - s_map) <= lp.rho + 1e-9}
