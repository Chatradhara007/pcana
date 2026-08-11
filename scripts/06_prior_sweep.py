"""Prior sensitivity sweep over the extracted loci.

Section VI-E fixed one configuration before results were seen
(PREREGISTRATION.md, frozen 2026-07-28):

    indel_rate=0.0, allele_prior=0.02, delta_range=+/-3, VAF floor=0.10,
    max_depth=60, model=E2, mode=diploid, --require-call, max_per_class=300,
    seed=1

This script re-runs Table III over a grid around that point and reports median
rho per class per configuration, so a reader can see how much of the result is
the data and how much is the prior. The pre-registered cell is flagged
`pre_registered: true` in the output and must reproduce the recorded numbers;
every other cell is POST-HOC (this script was added 2026-08-11, after the lock)
and is labelled as such in the JSON and on stdout.

    python scripts/06_prior_sweep.py --loci loci.npz --json-out results/prior_sweep.json

By default each axis is swept one at a time through the pre-registered baseline
-- the standard sensitivity design, and 20-odd configurations rather than the
~2600 of a full 5-way product. `--grid` computes the full Cartesian product
instead, if you want the actual surface and have the compute.

Two axes are known to be inert in the shipped pipeline, and the sweep detects
this rather than asserting it (see `inert_axes` in the output):

  indel_rate  enters only the *haploid* posterior (`locus_posterior` adds
              `_log_prior` to `lp.post`). `genotype_posterior` rebuilds from
              `lp.read_ll`, `lp.ks` and `lp.k_ref`, none of which depend on it.
              In diploid mode -- the pre-registered mode -- it does nothing.

  delta       `genotype_posterior(max_alt_delta=3)` filters genotypes to
              |k - k_ref| <= 3, and 04_analyze_loci.py never couples that to
              delta_range. So in the pipeline as shipped, delta > 3 adds
              hypotheses that the genotype filter immediately discards. This
              script couples them by default so the axis says something above 3;
              pass --fixed-max-alt-delta 3 to reproduce 04's exact behaviour.
"""
import sys, os, argparse, itertools, json, time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np

from pcana import emissions as em
from pcana.posterior import ReadSegment, locus_posterior, genotype_posterior
from pcana.stats import permutation_test

CLASSES = ("artifact", "genuine", "control")

# Section VI-E, frozen 2026-07-28. Do not edit: the sweep locates this point in
# its own grid and flags it, so changing it silently relabels the record.
PREREG = {"indel_rate": 0.0, "allele_prior": 0.02, "delta": 3,
          "vaf_floor": 0.10, "max_depth": 60}

# The VAF grid genotype_posterior uses when none is supplied.
DEFAULT_VAF_GRID = (0.10, 0.20, 0.30, 0.40, 0.50, 0.65, 0.85, 1.0)

AXES = {
    "indel_rate":   [0.0, 1e-4, 1e-3, 1e-2, 0.05],
    "allele_prior": [0.002, 0.02, 0.10, 0.50],
    "delta":        [1, 2, 3, 4, 5],
    "vaf_floor":    [0.02, 0.05, 0.10, 0.20, 0.30],
    "max_depth":    [10, 20, 30, 45, 60],
}


def vaf_grid(floor):
    """The default grid with everything below `floor` dropped, and `floor`
    itself included. At floor=0.10 this reproduces DEFAULT_VAF_GRID exactly, so
    the pre-registered cell is untouched by this construction."""
    g = [v for v in DEFAULT_VAF_GRID if v >= floor]
    if not g or abs(g[0] - floor) > 1e-12:
        g = [floor] + g
    return np.array(g, float)


def build_configs(axes, baseline, grid=False):
    """One-at-a-time through `baseline`, or the full Cartesian product."""
    if grid:
        keys = list(axes)
        return [dict(zip(keys, vals)) for vals in itertools.product(*axes.values())]
    seen, out = set(), []
    for name in axes:
        for v in axes[name]:
            cfg = dict(baseline, **{name: v})
            key = tuple(sorted(cfg.items()))
            if key in seen:
                continue
            seen.add(key)
            cfg["_axis"] = name
            out.append(cfg)
    return out


def is_prereg(cfg):
    return all(abs(cfg[k] - PREREG[k]) < 1e-12 for k in PREREG)


def group_key(cfg):
    """Configurations sharing this key share their `locus_posterior` results.

    Every parameter locus_posterior reads is in the key. indel_rate is included
    even though it is expected to be inert in diploid mode: leaving it out would
    make `find_inert_axes` report an inertness this script had itself imposed,
    which is worthless as evidence. The saving is not worth a circular finding.

    What is left to share is allele_prior and vaf_floor, which enter only
    genotype_posterior -- and that rebuilds from the cached read-likelihood
    matrix, so those axes cost essentially nothing.
    """
    return (cfg["delta"], cfg["max_depth"], cfg["indel_rate"])


def run_config_group(loci, cfgs, model, mode, max_per_class, min_depth,
                     require_call, couple, fixed_mad):
    """Score every locus once at this group's (delta, max_depth), then evaluate
    each configuration in the group off the cached read likelihoods."""
    acc = {id(c): {"rho": {c2: [] for c2 in CLASSES},
                   "called": {c2: 0 for c2 in CLASSES},
                   "seen": {c2: 0 for c2 in CLASSES}} for c in cfgs}
    delta, max_depth = cfgs[0]["delta"], cfgs[0]["max_depth"]

    for cls in CLASSES:
        for loc in loci[cls][:max_per_class]:
            pairs = loc["reads"][:max_depth]
            if len(pairs) < min_depth:
                continue
            reads = [ReadSegment(s, np.asarray(q, float)) for s, q in pairs]
            if not reads:
                continue
            lp = locus_posterior(loc["window"], loc["start"], loc["end"],
                                 loc["base"], reads, model,
                                 delta_range=range(-delta, delta + 1),
                                 indel_rate=cfgs[0]["indel_rate"],
                                 kind=loc["kind"], truth_k=loc.get("truth_k"))
            for c in cfgs:
                a = acc[id(c)]
                a["seen"][cls] += 1
                if mode == "haploid":
                    r, called = lp.rho, lp.k_map != lp.k_ref
                else:
                    gp = genotype_posterior(
                        lp, vaf_grid=vaf_grid(c["vaf_floor"]),
                        max_alt_delta=(c["delta"] if couple else fixed_mad),
                        allele_prior=c["allele_prior"])
                    r, called = gp.rho, set(gp.gt_map) != {gp.k_ref}
                a["called"][cls] += int(called)
                if require_call and not called:
                    continue
                a["rho"][cls].append(float(r))
    return acc


def summarise(a, seed):
    med = {c: (float(np.median(a["rho"][c])) if a["rho"][c] else None)
           for c in CLASSES}
    row = {"median_rho": med,
           "n": {c: len(a["rho"][c]) for c in CLASSES},
           "n_scored": dict(a["seen"]),
           "call_rate": {c: (a["called"][c] / a["seen"][c] if a["seen"][c] else None)
                         for c in CLASSES}}
    if len(a["rho"]["artifact"]) >= 3 and len(a["rho"]["genuine"]) >= 3:
        t = permutation_test(a["rho"]["artifact"], a["rho"]["genuine"], seed=seed)
        row["criterion1"] = {"diff": t["observed_diff"], "p_value": t["p_value"],
                             "sided": t["sided"]}
    else:
        row["criterion1"] = None
    return row


def find_inert_axes(rows):
    """An axis is inert if moving it never changes any class median. Detected
    from the results rather than asserted, so the claim in this module's
    docstring is checked on every run instead of rotting.

    An axis with no surviving loci is *undetermined*, not inert: every median is
    None, which compares equal without any evidence behind it. Those are
    reported separately so an empty run cannot masquerade as a robustness
    finding.
    """
    inert, undetermined = [], []
    for name in AXES:
        vals = [r for r in rows if r.get("axis") == name]
        if len(vals) < 2:
            continue
        if not any(v is not None for r in vals for v in r["median_rho"].values()):
            undetermined.append(name)
            continue
        meds = {tuple(sorted(r["median_rho"].items(), key=str)) for r in vals}
        if len(meds) == 1:
            inert.append(name)
    return sorted(inert), sorted(undetermined)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--loci", required=True, help="loci.npz from 03_extract_loci.py")
    p.add_argument("--model", default="E2", choices=["E0", "E1", "E2", "E3"])
    p.add_argument("--mode", default="diploid", choices=["haploid", "diploid"])
    p.add_argument("--max-per-class", type=int, default=300)
    p.add_argument("--min-depth", type=int, default=8)
    p.add_argument("--no-require-call", dest="require_call", action="store_false",
                   help="pre-registered config uses --require-call, so it is the default")
    p.add_argument("--grid", action="store_true",
                   help="full Cartesian product instead of one-at-a-time")
    p.add_argument("--fixed-max-alt-delta", type=int, default=None,
                   help="pin genotype_posterior's max_alt_delta instead of "
                        "coupling it to delta; pass 3 to reproduce 04_analyze_loci.py")
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--json-out", default="results/prior_sweep.json")
    a = p.parse_args()

    couple = a.fixed_max_alt_delta is None
    model = {"E0": em.E0Static, "E1": em.E1Phred,
             "E2": em.E2Homopolymer, "E3": em.E3Learned}[a.model]()
    z = np.load(a.loci, allow_pickle=True)
    loci = {c: list(z[c]) if c in z else [] for c in CLASSES}

    configs = build_configs(AXES, PREREG, grid=a.grid)
    groups = {}
    for c in configs:
        groups.setdefault(group_key(c), []).append(c)

    print(f"model={model.name} mode={a.mode} require_call={a.require_call} "
          f"max_per_class={a.max_per_class}")
    print(f"{len(configs)} configurations in {len(groups)} likelihood groups "
          f"({'full grid' if a.grid else 'one-at-a-time about the pre-registered point'})")
    print("POST-HOC: this sweep was added 2026-08-11, after the 2026-07-28 lock.")
    print("Only the cell flagged pre_registered reproduces a pre-specified number.\n")

    t0 = time.time()
    rows = []
    for gi, (key, cfgs) in enumerate(groups.items(), 1):
        acc = run_config_group(loci, cfgs, model, a.mode, a.max_per_class,
                               a.min_depth, a.require_call, couple,
                               a.fixed_max_alt_delta)
        for c in cfgs:
            row = summarise(acc[id(c)], a.seed)
            row["config"] = {k: v for k, v in c.items() if not k.startswith("_")}
            row["axis"] = c.get("_axis")
            row["pre_registered"] = is_prereg(c)
            row["post_hoc"] = not row["pre_registered"]
            rows.append(row)
        print(f"  group {gi}/{len(groups)} delta={key[0]} max_depth={key[1]} "
              f"indel_rate={key[2]} ({len(cfgs)} configs, "
              f"{time.time()-t0:.0f}s)", flush=True)

    inert, undetermined = find_inert_axes(rows)

    print(f"\n{'axis':<14}{'value':>9}{'artifact':>11}{'genuine':>11}{'control':>11}"
          f"{'n a/g/c':>16}  ")
    print("-" * 78)
    for r in sorted(rows, key=lambda r: (r["axis"] or "", str(r["config"]))):
        ax = r["axis"] or "grid"
        val = r["config"].get(ax, "") if ax in AXES else ""
        m = r["median_rho"]
        fmt = lambda v: f"{v:.4f}" if v is not None else "--"
        star = "  <- PRE-REGISTERED" if r["pre_registered"] else ""
        n = r["n"]
        counts = "/".join(str(n[c]) for c in CLASSES)
        print(f"{ax:<14}{str(val):>9}{fmt(m['artifact']):>11}{fmt(m['genuine']):>11}"
              f"{fmt(m['control']):>11}{counts:>16}{star}")

    if undetermined:
        print(f"\nUNDETERMINED axes (no locus survived; medians are all null, so "
              f"nothing was\nmeasured): {', '.join(undetermined)}")
        if a.require_call:
            print("  --require-call drops loci with no non-reference call. If the "
                  "call rates\n  above are 0, every locus was filtered out and this "
                  "run says nothing about\n  sensitivity. Re-run with "
                  "--no-require-call to sweep on all scored loci.")
    if inert:
        print(f"\nInert axes (median rho identical at every value): {', '.join(inert)}")
        if "indel_rate" in inert and a.mode == "diploid":
            print("  indel_rate enters only lp.post; genotype_posterior rebuilds "
                  "from lp.read_ll,\n  so it cannot move rho in diploid mode. The "
                  "pre-registered value was a non-choice.")
        if "max_depth" in inert:
            print("  max_depth is flat: check the per-locus read counts. If every "
                  "locus already\n  carries fewer reads than the smallest swept "
                  "depth, no value subsets anything.")

    # Saturation is a per-value property, not a whole-axis one, so it is reported
    # separately from `inert`: delta below the cap still moves rho.
    capped = [d for d in AXES["delta"] if not couple and d > a.fixed_max_alt_delta]
    if capped:
        print(f"\ndelta {capped} exceed max_alt_delta={a.fixed_max_alt_delta}: "
              f"genotype_posterior\ndiscards the extra hypotheses, so those rows "
              f"repeat delta={a.fixed_max_alt_delta}. This is what\n"
              f"04_analyze_loci.py does -- it never couples delta_range to "
              f"max_alt_delta.")

    out = {"generated": time.strftime("%Y-%m-%dT%H:%M:%S"),
           "post_hoc": True, "added": "2026-08-11",
           "note": ("Sweep added after the 2026-07-28 pre-registration lock. Every "
                    "cell except the one flagged pre_registered is post-hoc and may "
                    "not replace the pre-registered result."),
           "prereg_point": dict(PREREG),
           "fixed": {"model": model.name, "mode": a.mode,
                     "require_call": a.require_call,
                     "max_per_class": a.max_per_class, "min_depth": a.min_depth,
                     "seed": a.seed,
                     "max_alt_delta": "coupled to delta" if couple
                                      else a.fixed_max_alt_delta},
           "axes": AXES, "design": "grid" if a.grid else "one-at-a-time",
           "inert_axes": inert, "undetermined_axes": undetermined,
           "delta_capped_by_max_alt_delta": capped,
           "n_configs": len(rows), "surface": rows,
           "elapsed_s": round(time.time() - t0, 1)}
    os.makedirs(os.path.dirname(os.path.abspath(a.json_out)), exist_ok=True)
    json.dump(out, open(a.json_out, "w"), indent=2, default=str)
    print(f"\nwrote {a.json_out}  ({time.time()-t0:.0f}s)")


if __name__ == "__main__":
    main()
