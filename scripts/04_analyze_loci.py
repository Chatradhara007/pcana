"""Run Table III on real extracted loci.

This closes the loop: extract_loci.py writes loci.npz from a BAM + truth VCF,
and this script turns it into Table III with confidence intervals and the
falsification-criterion-1 verdict. Identical analysis code to the synthetic
path, so the two are directly comparable.

    python scripts/extract_loci.py --ref ... --bam ... --truth-vcf ... \
        --mask-bed ... --chroms chr20 --out loci.npz
    python scripts/analyze_loci.py --loci loci.npz --model E2 --require-call
"""
import sys, os, argparse, csv, io, json, time
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from pcana import emissions as em
from pcana.posterior import (ReadSegment, locus_posterior, genotype_posterior,
                             reordering_fraction)
from pcana.stats import summarize, permutation_test

CLASSES = ("artifact", "genuine", "control")

# column names BigMHC and friends use for the presentation score
SCORE_KEYS = ("bigmhc_el", "bigmhc_im", "bigmhc", "presentation", "score",
              "pred", "prediction", "el_score")


def load(path):
    z = np.load(path, allow_pickle=True)
    return {c: list(z[c]) if c in z else [] for c in CLASSES}


def score(loc, model, delta, mode, allele_prior):
    reads = [ReadSegment(s, np.asarray(q, float)) for s, q in loc["reads"]]
    if not reads:
        return None
    lp = locus_posterior(loc["window"], loc["start"], loc["end"], loc["base"],
                         reads, model, delta_range=range(-delta, delta + 1),
                         kind=loc["kind"], truth_k=loc.get("truth_k"))
    if mode == "haploid":
        return dict(rho=lp.rho, rho_frame=lp.frame_uncertainty,
                    called=lp.k_map != lp.k_ref, depth=len(reads),
                    tract_len=lp.k_ref, key=loc.get("key", ""))
    gp = genotype_posterior(lp, allele_prior=allele_prior)
    return dict(rho=gp.rho, rho_frame=gp.frame_uncertainty,
                called=set(gp.gt_map) != {gp.k_ref}, depth=len(reads),
                tract_len=lp.k_ref, key=loc.get("key", ""))


def _floats(vals):
    try:
        return [float(v) for v in vals]
    except (TypeError, ValueError):
        return None


def _pick(keys):
    lower = {str(k).strip().lower(): k for k in keys}
    for want in SCORE_KEYS:
        if want in lower:
            return lower[want]
    return None


def load_score_dist(path):
    """Read a list of presentation scores (BigMHC output) from `path`.

    Accepts JSON (a bare list, a list of objects, or an object holding a list),
    CSV/TSV with a header, or one score per line. For delimited input the column
    is chosen by name from SCORE_KEYS, falling back to the last fully-numeric
    column. Returns (scores, description); the description is printed so the
    parse can be checked -- silently reading the wrong column would move the
    headline number without changing anything visible.
    """
    ext = os.path.splitext(path)[1].lower()

    if ext == ".json":
        obj = json.load(open(path))
        if isinstance(obj, dict):
            lists = {k: v for k, v in obj.items() if isinstance(v, list)}
            key = _pick(lists) or (next(iter(lists)) if len(lists) == 1 else None)
            if key is None:
                raise SystemExit(f"--score-dist {path}: no obvious score list; "
                                 f"keys are {sorted(obj)}")
            obj = lists[key]
            src = f"JSON object, key {key!r}"
        else:
            src = "JSON list"
        if obj and isinstance(obj[0], dict):
            key = _pick(obj[0]) or None
            if key is None:
                raise SystemExit(f"--score-dist {path}: list of objects with no "
                                 f"score-like key; keys are {sorted(obj[0])}")
            vals = _floats([r[key] for r in obj])
            src += f", field {key!r}"
        else:
            vals = _floats(obj)
        if vals is None:
            raise SystemExit(f"--score-dist {path}: values are not numeric")
        return np.asarray(vals, float), src

    text = open(path).read()
    rows = [r for r in text.splitlines() if r.strip() and not r.startswith("#")]
    if not rows:
        raise SystemExit(f"--score-dist {path}: file is empty")

    delim = "\t" if "\t" in rows[0] else ("," if "," in rows[0] else None)
    if delim is None:
        vals = _floats(rows)
        if vals is None:
            raise SystemExit(f"--score-dist {path}: expected one score per line")
        return np.asarray(vals, float), "one score per line"

    table = list(csv.reader(io.StringIO("\n".join(rows)), delimiter=delim))
    # a header has no numeric cell at all; a headerless data row like
    # "PEPT0<tab>0.12" does, even though it is not numeric throughout
    has_number = any(_floats([c]) is not None for c in table[0])
    header = None if has_number else table[0]
    body = table[1:] if header else table
    cols = list(zip(*body))
    if header:
        key = _pick(header)
        idx = header.index(key) if key else None
    else:
        idx = None
    if idx is None:                       # fall back to the last numeric column
        numeric = [i for i, c in enumerate(cols) if _floats(c) is not None]
        if not numeric:
            raise SystemExit(f"--score-dist {path}: no numeric column found")
        idx = numeric[-1]
    vals = _floats(cols[idx])
    if vals is None:
        raise SystemExit(f"--score-dist {path}: column {idx} is not numeric")
    name = header[idx] if header else f"column {idx}"
    return np.asarray(vals, float), f"{delim!r}-delimited, column {name!r}"


def reordering_analysis(rho_sets, scores, n_draw, seed):
    """Corollary 1 over repeated draws from the supplied score distribution.

    `reordering_fraction` wants a MAP presentation score per locus. We do not
    have one: rho is measured on chr20 tract posteriors and the scores are a
    separate BigMHC candidate distribution, with no key joining a tract to a
    peptide. So scores are drawn from the distribution and paired with loci at
    random, which assumes rho is independent of presentation score. That is
    defensible -- rho measures read-level tract ambiguity, the score measures
    peptide-MHC binding, and nothing links them -- but it is an assumption, and
    it is why this is reported as a spread over draws rather than as a single
    number (ANALYSIS.md P0-2: "Do not report a single matching draw").

    Sampling is without replacement where the score list is long enough, so each
    draw is a genuine subsample of the candidate distribution; with replacement
    otherwise. Which one was used is recorded in the output.
    """
    rng = np.random.default_rng(seed)
    out = {}
    for name, rhos in rho_sets.items():
        r = np.asarray(rhos, float)
        if len(r) < 2:
            continue
        replace = len(scores) < len(r)
        draws = np.array([
            reordering_fraction(rng.choice(scores, size=len(r), replace=replace), r)
            for _ in range(n_draw)])
        lo, hi = np.percentile(draws, [5, 95])
        out[name] = {"n_loci": int(len(r)), "n_draw": int(n_draw),
                     "with_replacement": bool(replace),
                     "median": float(np.median(draws)),
                     "p5": float(lo), "p95": float(hi),
                     "min": float(draws.min()), "max": float(draws.max())}
    return out


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--loci", required=True, help="loci.npz from extract_loci.py")
    p.add_argument("--model", default="E2", choices=["E0", "E1", "E2", "E3"])
    p.add_argument("--mode", default="diploid", choices=["haploid", "diploid"])
    p.add_argument("--delta", type=int, default=3)
    p.add_argument("--allele-prior", type=float, default=0.02)
    p.add_argument("--require-call", action="store_true")
    p.add_argument("--max-per-class", type=int, default=300)
    p.add_argument("--min-depth", type=int, default=8)
    p.add_argument("--json-out", default="table3.json")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--score-dist", default="",
                   help="file of real presentation scores (BigMHC output: JSON "
                        "list, CSV/TSV with a header, or one score per line). "
                        "Enables the Corollary 1 reorderable-pair fraction.")
    p.add_argument("--reorder-draws", type=int, default=200,
                   help="score/locus pairings to average the reorderable "
                        "fraction over")
    p.add_argument("--e2-table", default="",
                   help="e2_table.json from 07_fit_e2.py. Replaces E2's "
                        "hand-set exponential with the empirical "
                        "(base, tract_length) -> P(indel) table.")
    a = p.parse_args()

    model = {"E0": em.E0Static, "E1": em.E1Phred,
             "E2": em.E2Homopolymer, "E3": em.E3Learned}[a.model]()
    loci = load(a.loci)

    if a.e2_table:
        fitted = em.e2_from_fit(a.e2_table)
        if a.model == "E2":
            model = fitted
        elif a.model == "E3":
            model.fallback = fitted      # E3 falls back to E2 off the pdel track
        else:
            print(f"WARNING: --e2-table has no effect on {a.model}; it "
                  f"parameterises E2's gap costs only.")
        if a.model in ("E2", "E3"):
            fit = json.load(open(a.e2_table))
            print(f"E2 gap costs loaded from {a.e2_table}: "
                  f"{len(fitted.table)} empirical cells, "
                  f"fallback base_rate={fitted.base_rate:.5f} "
                  f"growth={fitted.growth:.4f} knee={fitted.knee}")
            fit_chroms = set(fit.get("fit_chroms") or [])
            locus_chroms = {str(l.get("key", "")).split(":")[0]
                            for c in CLASSES for l in loci[c]} - {""}
            overlap = fit_chroms & locus_chroms
            if overlap:
                print(f"  WARNING: the error table was fitted on "
                      f"{sorted(overlap)}, which the loci also come from. "
                      f"The gap costs have seen these reads, so rho is partly "
                      f"fitted to its own noise. Refit on held-out chromosomes.")
    rho = {c: [] for c in CLASSES}
    rho_f = {c: [] for c in CLASSES}
    ncalled = {c: 0 for c in CLASSES}
    depths = {c: [] for c in CLASSES}
    per_locus = []      # full records, so figures can be regenerated without rerunning

    t0 = time.time()
    for c in CLASSES:
        for i, loc in enumerate(loci[c][: a.max_per_class]):
            if len(loc["reads"]) < a.min_depth:
                continue
            r = score(loc, model, a.delta, a.mode, a.allele_prior)
            if r is None:
                continue
            ncalled[c] += int(r["called"])
            depths[c].append(r["depth"])
            if a.require_call and not r["called"]:
                continue
            rho[c].append(r["rho"])
            rho_f[c].append(r["rho_frame"])
            per_locus.append({"locus_class": c, **r})
            if (i + 1) % 25 == 0:
                print(f"  {c}: {i+1} loci ({time.time()-t0:.0f}s)", flush=True)

    labels = {"artifact": "Homopolymer artifact (>= 8 bp)",
              "genuine": "Genuine frameshift indel",
              "control": "Clean high-complexity control"}
    print(f"\nmodel={model.name}  mode={a.mode}  require_call={a.require_call}")
    print("\nTABLE III  Posterior residual mass rho by locus class")
    print(f"{'Locus class':<34}{'Median rho':>12}{'IQR':>22}{'95% CI':>22}{'n':>6}{'med depth':>11}")
    print("-" * 107)
    summaries = []
    for c in CLASSES:
        if len(rho[c]) < 3:
            print(f"{labels[c]:<34}{'insufficient loci':>12}{'':>44}{len(rho[c]):>6}")
            continue
        s = summarize(rho[c], labels[c], seed=a.seed)
        summaries.append(s)
        md = int(np.median(depths[c])) if depths[c] else 0
        print(f"{labels[c]:<34}{s['median']:>12.4f}"
              f"{'[%.4f, %.4f]' % (s['iqr_lo'], s['iqr_hi']):>22}"
              f"{'[%.4f, %.4f]' % (s['ci_lo'], s['ci_hi']):>22}{s['n']:>6}{md:>11}")

    print(f"\nCall rates (before --require-call filtering)")
    for c in CLASSES:
        tot = len(loci[c][: a.max_per_class])
        print(f"  {labels[c]:<34} {ncalled[c]}/{tot} loci produced a non-reference call")

    if len(rho["artifact"]) >= 3 and len(rho["genuine"]) >= 3:
        t = permutation_test(rho["artifact"], rho["genuine"], seed=a.seed)
        holds = t["observed_diff"] > 0 and t["p_value"] < 0.05
        print(f"\nFalsification criterion 1")
        print(f"  median rho difference (artifact - genuine): {t['observed_diff']:+.4f}")
        print(f"  permutation p: {t['p_value']:.4g}")
        print(f"  VERDICT: {'PRECONDITION HOLDS -- build Stage 3' if holds else 'PRECONDITION FAILS -- Proposition 3 does not apply'}")
        if holds:
            allr = np.array(rho["artifact"] + rho["genuine"])
            print(f"\n  Median rho at artifacts is {np.median(rho['artifact']):.3f}. By")
            print(f"  Proposition 2, marginalisation can only reorder candidate pairs")
            print(f"  whose presentation scores differ by less than the sum of their")
            print(f"  residual masses -- so a typical reorderable gap is ~{2*np.median(allr):.3f}.")
            print(f"  Ask whether that is large relative to real BigMHC score spreads")
            print(f"  before committing to Stage 3.  (--score-dist answers this")
            print(f"  directly; see the reorderable-pair fraction below.)")

    # ---- Corollary 1: reorderable pair fraction --------------------------
    reorder = None
    if a.score_dist:
        scores, src = load_score_dist(a.score_dist)
        rho_sets = {labels[c]: rho[c] for c in CLASSES}
        rho_sets["Candidates (artifact + genuine)"] = rho["artifact"] + rho["genuine"]
        res = reordering_analysis(rho_sets, scores, a.reorder_draws, a.seed)

        print(f"\nCorollary 1  Fraction of candidate pairs marginalisation could reorder")
        print(f"  POST-HOC: this analysis was added 2026-08-11, after the "
              f"2026-07-28 pre-registration lock.")
        print(f"  It is not part of Section VI-E and does not bear on criterion 1.")
        print(f"  scores : {a.score_dist}")
        print(f"           n={len(scores)}, parsed as {src}, "
              f"range [{scores.min():.4f}, {scores.max():.4f}], "
              f"median {np.median(scores):.4f}")
        if scores.min() < 0.0 or scores.max() > 1.0:
            print(f"  WARNING: scores fall outside [0, 1]. rho is a probability "
                  f"mass, so |f*_a - f*_b| < rho_a + rho_b only means something "
                  f"if the scores are on the same scale. Treat the numbers below "
                  f"as uninterpretable until that is reconciled.")
        print(f"  pairing: random, {a.reorder_draws} draws "
              f"({'with' if any(v['with_replacement'] for v in res.values()) else 'without'}"
              f" replacement); rho assumed independent of presentation score")
        print(f"\n{'Set':<34}{'n':>6}{'reorderable':>14}{'5-95% over draws':>24}")
        print("-" * 78)
        for name, v in res.items():
            print(f"{name:<34}{v['n_loci']:>6}{v['median']:>13.4f} "
                  f"{'[%.4f, %.4f]' % (v['p5'], v['p95']):>24}")
        head = res.get("Candidates (artifact + genuine)")
        if head:
            print(f"\n  {head['median']:.2%} of candidate pairs have presentation scores "
                  f"closer together\n  than the sum of their residual masses. That is the "
                  f"ceiling on how many pairs\n  marginalisation could reorder -- an upper "
                  f"bound, not an expected effect:")
            print(f"  reordering a pair still requires the posterior to actually move it.")
            if head["median"] < 0.01:
                print(f"  At under 1%, no Stage 3 method can move precision@20 "
                      f"materially on this\n  candidate distribution, however good it is.")
        reorder = {"score_dist": a.score_dist, "parsed_as": src,
                   "n_scores": int(len(scores)),
                   "score_min": float(scores.min()), "score_max": float(scores.max()),
                   "score_median": float(np.median(scores)),
                   "post_hoc": True, "added": "2026-08-11",
                   "pairing": "random score/locus assignment",
                   "by_set": res}
    else:
        print(f"\nCorollary 1 reorderable-pair fraction: skipped "
              f"(pass --score-dist to enable)")

    json.dump({"config": vars(a), "table3": summaries,
               "rho": rho, "rho_frame": rho_f, "call_counts": ncalled,
               "reordering": reorder, "per_locus": per_locus},
              open(a.json_out, "w"), indent=2, default=str)
    print(f"\nwrote {a.json_out}   ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
