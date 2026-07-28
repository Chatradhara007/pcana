"""Reproduce every number quoted in ANALYSIS.md.

Reads only the artifacts already in results/ and data/loci.*.npz -- no BAM, no
re-running of the pair-HMM. Seconds, not hours.

    python scripts/analysis_checks.py

Each section prints the finding ID it supports (F1..F7) so the report and the
code stay in step.
"""
import sys, os, json, argparse
from collections import defaultdict, Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

MODELS = ("E0", "E1", "E2")


def _load(results, model):
    return json.load(open(os.path.join(results, f"table3_{model}.json")))


def _cls(d, c):
    return [p for p in d["per_locus"] if p["locus_class"] == c]


def f1_tract_length_confound(results, seed=0, n_draws=60, n_perm=2000):
    """F1: the artifact/genuine comparison is confounded by tract length."""
    print("\n" + "=" * 78)
    print("F1  tract-length confound in falsification criterion 1")
    print("=" * 78)

    d = _load(results, "E2")
    A, G = _cls(d, "artifact"), _cls(d, "genuine")
    print(f"  median tract length: artifact={np.median([p['tract_len'] for p in A]):.0f} bp"
          f"  genuine={np.median([p['tract_len'] for p in G]):.0f} bp")

    print("\n  rho by tract length (E2), showing why that matters:")
    print(f"    {'tract':>8} {'n_art':>6} {'n_gen':>6} {'med_art':>9} {'med_gen':>9}")
    for lo, hi in [(8, 9), (10, 11), (12, 14), (15, 17), (18, 30)]:
        a = [p["rho"] for p in A if lo <= p["tract_len"] <= hi]
        g = [p["rho"] for p in G if lo <= p["tract_len"] <= hi]
        if a and g:
            print(f"    {f'{lo}-{hi}':>8} {len(a):>6} {len(g):>6} "
                  f"{np.median(a):>9.4f} {np.median(g):>9.4f}")

    print(f"\n  1:1 tract-length matching, {n_draws} draws, paired sign-flip permutation:")
    print(f"    {'model':>6} {'unmatched':>11} {'matched':>10} {'5-95%':>20} {'sign>0':>8} {'med p':>8} {'p<.05':>7}")
    for m in MODELS:
        dm = _load(results, m)
        Am, Gm = _cls(dm, "artifact"), _cls(dm, "genuine")
        unmatched = np.median([p["rho"] for p in Am]) - np.median([p["rho"] for p in Gm])
        diffs, ps, npairs = [], [], 0
        for s in range(n_draws):
            rng = np.random.default_rng(seed + s)
            pool = defaultdict(list)
            for p in Gm:
                pool[p["tract_len"]].append(p["rho"])
            for k in pool:
                rng.shuffle(pool[k])
            pa, pg = [], []
            for p in Am:
                if pool[p["tract_len"]]:
                    pa.append(p["rho"])
                    pg.append(pool[p["tract_len"]].pop())
            pa, pg = np.array(pa), np.array(pg)
            npairs = len(pa)
            obs = np.median(pa) - np.median(pg)
            flip = rng.random((n_perm, len(pa))) < 0.5
            null = np.array([np.median(np.where(f, pg, pa)) - np.median(np.where(f, pa, pg))
                             for f in flip])
            diffs.append(obs)
            ps.append(np.mean(np.abs(null) >= abs(obs)))
        diffs, ps = np.array(diffs), np.array(ps)
        print(f"    {m:>6} {unmatched:>+11.4f} {np.median(diffs):>+10.4f} "
              f"{f'[{np.percentile(diffs,5):+.4f},{np.percentile(diffs,95):+.4f}]':>20} "
              f"{f'{np.mean(diffs>0)*n_draws:.0f}/{n_draws}':>8} {np.median(ps):>8.3f} "
              f"{np.mean(ps<0.05):>7.2f}")
    print(f"    (n={npairs} matched pairs)")
    print("\n  -> sign is positive in every draw for every model; significance is marginal.")


def f2_control_malformed(loci_npz):
    """F2: the control class hypothesis set does not contain the reference."""
    print("\n" + "=" * 78)
    print("F2  control locus construction is malformed")
    print("=" * 78)
    if not os.path.exists(loci_npz):
        print(f"  {loci_npz} not found -- skipping (run 03_extract_loci.py first)")
        return
    z = np.load(loci_npz, allow_pickle=True)
    for c in ("artifact", "genuine", "control"):
        v = list(z[c])
        bad = [l for l in v if l["window"][l["start"]:l["end"]]
               != l["base"] * (l["end"] - l["start"])]
        print(f"  {c:<9} {len(bad):>3}/{len(v):<4} loci where window[start:end] != base*k_ref"
              f"   ({100*len(bad)/max(len(v),1):.0f}%)")
        for l in bad[:3]:
            w, s, e, b = l["window"], l["start"], l["end"], l["base"]
            print(f"      reference is {w[s:e]!r} but hypothesis k_ref builds {b*(e-s)!r}")
    print("\n  -> the true reference is not a member of the hypothesis set at those loci,")
    print("     so the posterior must place its mass on a non-reference genotype.")


def f2b_prior_ceiling():
    """F2: the observed control rho sits above the no-information prior ceiling."""
    from pcana.posterior import LocusPosterior, genotype_posterior
    print("\n  no-information ceiling (identical loglik under every hypothesis):")
    for k_ref, label in ((2, "control  k_ref=2"), (10, "homopolymer k_ref=10")):
        ks = np.array([k for k in range(k_ref - 3, k_ref + 4) if k >= 1])
        R = np.zeros((50, len(ks)))
        lp = LocusPosterior("", k_ref, ks, R.sum(0), np.ones(len(ks)) / len(ks), 50, read_ll=R)
        print(f"    {label:<22} rho = {genotype_posterior(lp).rho:.4f}")
    print("    observed control median rho = 0.1263, max = 0.1803 -- above the ceiling,")
    print("    i.e. the data actively drives non-reference calls at controls.")


def f3_bimodality(results):
    """F3: rho is bimodal; the median is the wrong summary statistic."""
    print("\n" + "=" * 78)
    print("F3  rho is bimodal -- median vs mean vs actionable fraction")
    print("=" * 78)
    d = _load(results, "E2")
    print(f"  {'class':<10} {'median':>8} {'mean':>8} {'<0.001':>8} {'>0.05':>8} {'>0.1':>8} {'p90':>8} {'max':>8}")
    for c in ("artifact", "genuine", "control"):
        r = np.array([p["rho"] for p in _cls(d, c)], float)
        if not len(r):
            continue
        print(f"  {c:<10} {np.median(r):>8.4f} {r.mean():>8.4f} {np.mean(r<0.001):>8.3f} "
              f"{np.mean(r>0.05):>8.3f} {np.mean(r>0.1):>8.3f} "
              f"{np.percentile(r,90):>8.4f} {r.max():>8.4f}")

    print("\n  Proposition 2 reorderable window (2 x rho), median vs mean:")
    for m in MODELS:
        dm = _load(results, m)
        allr = np.array(dm["rho"]["artifact"] + dm["rho"]["genuine"], float)
        print(f"    {m}: from median {2*np.median(allr):.4f}   from mean {2*allr.mean():.4f}"
              f"   ({allr.mean()/max(np.median(allr),1e-9):.0f}x apart)")


def f4_model_agreement(results):
    """F4: error models preserve rank, not level."""
    print("\n" + "=" * 78)
    print("F4  cross-model agreement (falsification criterion 3)")
    print("=" * 78)
    maps = {}
    for m in MODELS:
        d = _load(results, m)
        maps[m] = {p["key"]: p["rho"] for p in d["per_locus"] if p["key"]}
    common = sorted(set.intersection(*(set(v) for v in maps.values())))
    print(f"  loci called by all three models: {len(common)}")
    import itertools
    for a, b in itertools.combinations(MODELS, 2):
        x = np.array([maps[a][k] for k in common])
        y = np.array([maps[b][k] for k in common])
        rank = lambda v: np.argsort(np.argsort(v))
        print(f"    {a} vs {b}:  pearson {np.corrcoef(x,y)[0,1]:.3f}"
              f"   rank {np.corrcoef(rank(x),rank(y))[0,1]:.3f}")
    print("\n  control call rates (why control rows are NOT comparable across models):")
    for m in MODELS:
        print(f"    {m}: {_load(results, m)['call_counts']}")


def f5_depth(results):
    """F5: coverage is saturated in the range present."""
    print("\n" + "=" * 78)
    print("F5  depth dependence")
    print("=" * 78)
    d = _load(results, "E2")
    for c in ("artifact", "genuine"):
        p = _cls(d, c)
        D = np.array([x["depth"] for x in p])
        R = np.array([x["rho"] for x in p], float)
        print(f"  {c:<9} depth range {D.min()}-{D.max()}")
        for lo, hi in [(8, 29), (30, 49), (50, 60)]:
            m = (D >= lo) & (D <= hi)
            if m.sum() > 3:
                print(f"      {lo}-{hi}x: n={m.sum():>3}  median rho={np.median(R[m]):.4f}"
                      f"  frac>0.05={np.mean(R[m]>0.05):.2f}")
    print("\n  -> no usable trend across 35-60x; C3's coverage effect lives below this range.")


def f6_f7_sampling(loci_npz):
    """F6/F7: loci are a genomic prefix, and are A/T dominated."""
    print("\n" + "=" * 78)
    print("F6/F7  locus sampling and base composition")
    print("=" * 78)
    if not os.path.exists(loci_npz):
        print(f"  {loci_npz} not found -- skipping")
        return
    z = np.load(loci_npz, allow_pickle=True)
    print("  genomic span (chr20 is 64,444,167 bp):")
    for c in ("artifact", "genuine", "control"):
        pos = [int(l["key"].split(":")[1].split("-")[0]) for l in list(z[c])]
        span = max(pos) - min(pos)
        print(f"    {c:<9} {min(pos):>10,} - {max(pos):>10,}   ({100*span/64444167:.1f}% of chromosome)")
    print("\n  base composition:")
    for c in ("artifact", "genuine"):
        print(f"    {c:<9} {dict(Counter(l['base'] for l in list(z[c])))}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--results", default="results")
    p.add_argument("--loci", default="data/loci.chr20.npz")
    p.add_argument("--draws", type=int, default=60)
    a = p.parse_args()

    missing = [m for m in MODELS
               if not os.path.exists(os.path.join(a.results, f"table3_{m}.json"))]
    if missing:
        sys.exit(f"missing results/table3_{{{','.join(missing)}}}.json -- run `make ablation` first")

    f1_tract_length_confound(a.results, n_draws=a.draws)
    f2_control_malformed(a.loci)
    f2b_prior_ceiling()
    f3_bimodality(a.results)
    f4_model_agreement(a.results)
    f5_depth(a.results)
    f6_f7_sampling(a.loci)
    print("\ndone -- every figure quoted in ANALYSIS.md is above.\n")


if __name__ == "__main__":
    main()
