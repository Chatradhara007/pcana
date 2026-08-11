"""Fit E2's (base, tract_length) -> P(indel) table from held-out alignments.

E2Homopolymer ships with a parametric stand-in:

    P(indel in a tract of length L) ~= base_rate * exp(growth * max(0, L - knee))

with base_rate=0.006, growth=0.42, knee=4 -- numbers nobody measured. `E2Homopolymer.fit_from_counts` exists to replace that with an empirical table and
was never called by anything. This script calls it.

What is counted. For every reference homopolymer tract, over every read that
spans it with anchors on both sides, we ask whether the read shows the tract at
a different length than the reference does. That event -- not "an indel operation
appears somewhere in the CIGAR" -- is the one whose probability the pair-HMM's
gap-open transition needs, and it is what tract-level error tables in the ONT
literature report.

Tract length is read off the *read sequence*, as the longest run of the tract's
base within the aligned window, rather than off the CIGAR. At homopolymers the
aligner's choice of where to place a gap is arbitrary -- the same alignment can
be written with the deletion inside or just outside the run -- so CIGAR-derived
counts measure the aligner's tie-breaking as much as the basecaller's error.
The run length does not have that degree of freedom.

Held out means held out. Fit on chromosomes the analysis does not use: if the
same reads inform both the error model and the posterior, rho is fitted to its
own noise. The chromosomes used are recorded in the output and
04_analyze_loci.py warns if they overlap the loci it was given.

    python scripts/07_fit_e2.py --ref hg38.fa --bam hg002.bam \
        --chroms chr21 chr22 --json-out results/e2_table.json
    python scripts/04_analyze_loci.py --loci loci.npz --model E2 \
        --e2-table results/e2_table.json

Writes results/e2_table.json.
"""
import sys, os, argparse, json, math, time
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from pcana import emissions as em

BASES = ("A", "C", "G", "T")


def find_runs(seq):
    """(start, length, base) for every maximal run, vectorised.

    pcana.tracts.find_homopolymers is a per-character Python loop; over two
    whole chromosomes that dominates the runtime. This produces the same runs --
    tests/test_fit_e2.py asserts the two agree.
    """
    a = np.frombuffer(seq.encode("ascii", "ignore"), dtype=np.uint8)
    if a.size == 0:
        return np.empty(0, int), np.empty(0, int), np.empty(0, "U1")
    cut = np.flatnonzero(a[1:] != a[:-1]) + 1
    starts = np.concatenate(([0], cut))
    ends = np.concatenate((cut, [a.size]))
    keep = np.isin(a[starts], np.frombuffer(b"ACGT", dtype=np.uint8))
    starts, ends = starts[keep], ends[keep]
    bases = a[starts].view("S1").astype("U1")
    return starts, ends - starts, bases


def observed_tract_len(aln, start, end, base, pad):
    """Length of the tract as this read sees it, or None if the read does not
    anchor on both sides of it.

    Anchoring matters: a read whose alignment begins inside the tract shows a
    short run for reasons that have nothing to do with basecaller error, and
    counting it would inflate the indel rate at exactly the long tracts where
    reads are most likely to start mid-run.
    """
    ws, we = start - pad, end + pad
    q_at = {}
    for q, r in aln.get_aligned_pairs(matches_only=False):
        if r is None or not (ws <= r < we):
            continue
        q_at[r] = q
    if not q_at:
        return None
    # both flanks must carry an aligned base, else the read does not span
    left = [q_at.get(r) for r in range(ws, start)]
    right = [q_at.get(r) for r in range(end, we)]
    if not any(q is not None for q in left) or not any(q is not None for q in right):
        return None
    qs = [q for q in q_at.values() if q is not None]
    if len(qs) < 2:
        return None
    seq = aln.query_sequence
    if seq is None:
        return None
    sub = seq[min(qs): max(qs) + 1].upper()
    best = run = 0
    for ch in sub:
        run = run + 1 if ch == base else 0
        best = max(best, run)
    return best


def collect_counts(ref_fasta, bam_path, chroms, min_len, max_len, pad,
                   min_mapq, max_obs_per_cell, max_reads_per_tract, quiet=False):
    """{(base, tract_len): [n_indel, n_obs]} over the held-out chromosomes."""
    import pysam
    fa = pysam.FastaFile(ref_fasta)
    bam = pysam.AlignmentFile(bam_path)
    counts = defaultdict(lambda: [0, 0])
    t0 = time.time()

    for chrom in chroms:
        seq = fa.fetch(chrom).upper()
        starts, lengths, bases = find_runs(seq)
        sel = (lengths >= min_len) & (lengths <= max_len)
        starts, lengths, bases = starts[sel], lengths[sel], bases[sel]
        order = np.argsort(lengths, kind="stable")[::-1]   # rare long tracts first
        n_used = 0
        for i in order:
            s, L, b = int(starts[i]), int(lengths[i]), str(bases[i])
            cell = counts[(b, L)]
            if cell[1] >= max_obs_per_cell:
                continue
            if s - pad < 0 or s + L + pad > len(seq):
                continue
            n_reads = 0
            for aln in bam.fetch(chrom, max(0, s - pad), s + L + pad):
                if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                    continue
                if aln.mapping_quality < min_mapq:
                    continue
                obs = observed_tract_len(aln, s, s + L, b, pad)
                if obs is None:
                    continue
                cell[1] += 1
                cell[0] += int(obs != L)
                n_reads += 1
                if n_reads >= max_reads_per_tract or cell[1] >= max_obs_per_cell:
                    break
            n_used += 1
            if not quiet and n_used % 20000 == 0:
                print(f"  {chrom}: {n_used} tracts, "
                      f"{sum(c[1] for c in counts.values())} observations "
                      f"({time.time()-t0:.0f}s)", flush=True)
        if not quiet:
            print(f"  {chrom}: {n_used} tracts used "
                  f"({time.time()-t0:.0f}s)", flush=True)
    return {k: tuple(v) for k, v in counts.items()}


def fit_parametric(table, counts, knee_candidates=range(2, 9)):
    """Refit base_rate / growth / knee to the empirical points.

    The table only covers cells that met --min-obs. Everything else falls back to
    the parametric form, and that fallback is dominated by long tracts -- where
    the hand-set exponential is least trustworthy and matters most. Fitting it to
    the same data keeps a single story rather than an empirical head on a
    hand-set tail.

    Weighted least squares of log p on (L - knee) over L >= knee, weights n_obs.
    knee is chosen by scanning candidates and keeping the best weighted SSE.

    Caveat: cells whose rate has saturated -- where nearly every read misreads
    the tract -- are flat, not exponential, and pull growth down and base_rate
    up if the swept range reaches that far. Where the table covers a cell the
    table wins, so this only distorts extrapolation past the fitted range. Keep
    --max-len inside the range where the rate is still climbing.
    """
    pts = [(L, p, counts[(b, L)][1]) for (b, L), p in table.items()
           if p > 0 and counts[(b, L)][1] > 0]
    if len(pts) < 4:
        return None
    best = None
    for knee in knee_candidates:
        sub = [(L, p, w) for L, p, w in pts if L >= knee]
        if len(sub) < 3:
            continue
        x = np.array([L - knee for L, _, _ in sub], float)
        y = np.log(np.array([p for _, p, _ in sub], float))
        w = np.array([w for _, _, w in sub], float)
        X = np.vstack([np.ones_like(x), x]).T
        W = np.diag(w / w.sum())
        try:
            beta = np.linalg.solve(X.T @ W @ X, X.T @ W @ y)
        except np.linalg.LinAlgError:
            continue
        sse = float((w * (y - X @ beta) ** 2).sum() / w.sum())
        if best is None or sse < best["wsse"]:
            best = {"knee": int(knee), "base_rate": float(math.exp(beta[0])),
                    "growth": float(beta[1]), "wsse": sse, "n_points": len(sub)}
    if best is None:
        return None
    best["cap"] = float(min(0.9, max(p for _, p, _ in pts)))
    return best


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--ref", required=True)
    p.add_argument("--bam", required=True)
    p.add_argument("--chroms", nargs="+", required=True,
                   help="HELD-OUT chromosomes -- must not include the one "
                        "04_analyze_loci.py analyses")
    p.add_argument("--min-len", type=int, default=1)
    p.add_argument("--max-len", type=int, default=25)
    p.add_argument("--pad", type=int, default=3,
                   help="flank each side must anchor within")
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--min-obs", type=int, default=200,
                   help="cells with fewer observations are left to the "
                        "parametric fallback rather than tabulated from noise")
    p.add_argument("--max-obs-per-cell", type=int, default=20000)
    p.add_argument("--max-reads-per-tract", type=int, default=40)
    p.add_argument("--json-out", default="results/e2_table.json")
    a = p.parse_args()

    print(f"fitting E2 on held-out chromosomes: {', '.join(a.chroms)}")
    counts = collect_counts(a.ref, a.bam, a.chroms, a.min_len, a.max_len, a.pad,
                            a.min_mapq, a.max_obs_per_cell, a.max_reads_per_tract)
    kept = {k: v for k, v in counts.items() if v[1] >= a.min_obs}
    print(f"\n{len(counts)} cells observed, {len(kept)} with >= {a.min_obs} "
          f"observations")

    # The previously-dead code path: E2 estimates its own table, Laplace-smoothed.
    model = em.E2Homopolymer()
    model.fit_from_counts(kept)
    par = fit_parametric(model.table, kept)

    print(f"\n{'base':>5}{'L':>4}{'n_indel':>10}{'n_obs':>9}{'P(indel)':>11}"
          f"{'hand-set':>11}")
    print("-" * 50)
    hand = em.E2Homopolymer()
    for (b, L) in sorted(model.table, key=lambda k: (k[1], k[0])):
        ni, no = kept[(b, L)]
        print(f"{b:>5}{L:>4}{ni:>10}{no:>9}{model.table[(b, L)]:>11.5f}"
              f"{min(hand.cap, hand.base_rate * math.exp(hand.growth * max(0, L - hand.knee))):>11.5f}")

    if par:
        print(f"\nrefit fallback: base_rate={par['base_rate']:.5f} "
              f"growth={par['growth']:.4f} knee={par['knee']} cap={par['cap']:.4f}")
        print(f"  hand-set was : base_rate={hand.base_rate} "
              f"growth={hand.growth} knee={hand.knee} cap={hand.cap}")
    else:
        print("\nnot enough cells to refit the parametric fallback; it stays "
              "hand-set.\n  Widen --chroms or lower --min-obs before relying on "
              "long-tract rates.")

    out = {"generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
           "fit_chroms": list(a.chroms),
           "config": {k: v for k, v in vars(a).items() if k != "json_out"},
           "n_cells_observed": len(counts), "n_cells_kept": len(kept),
           "n_observations": int(sum(v[1] for v in counts.values())),
           "smoothing": "Laplace (n_indel + 0.5) / (n_obs + 1), via "
                        "E2Homopolymer.fit_from_counts",
           "parametric": par,
           "hand_set_parametric": {"base_rate": hand.base_rate,
                                   "growth": hand.growth, "knee": hand.knee,
                                   "cap": hand.cap},
           "table": [{"base": b, "tract_len": L, "p_indel": model.table[(b, L)],
                      "n_indel": kept[(b, L)][0], "n_obs": kept[(b, L)][1]}
                     for (b, L) in sorted(model.table, key=lambda k: (k[1], k[0]))]}
    os.makedirs(os.path.dirname(os.path.abspath(a.json_out)), exist_ok=True)
    json.dump(out, open(a.json_out, "w"), indent=2)
    print(f"\nwrote {a.json_out}")


if __name__ == "__main__":
    main()
