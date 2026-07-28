"""Step 5 -- figures for the paper, from table3.json.

Produces two things:

  fig_rho_vs_tract.png   rho against homopolymer tract length, coloured by
                         locus class. This is the figure that carries the
                         argument: if the hypothesis is right, artifact points
                         climb away from genuine points as tracts pass ~10 bp.
                         If the two clouds sit on top of each other, that is
                         your answer and it took one plot to get it.

  fig_rho_distribution.png   the same data as distributions, which is what
                             Table III summarises numerically.

Also writes table3.tex, a LaTeX booktabs table you can paste straight into
Section VII.

    python scripts/05_make_figures.py --json results/table3.json --outdir results/
"""
import sys, os, argparse, json
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLORS = {"artifact": "#c0392b", "genuine": "#2471a3", "control": "#7f8c8d"}
LABELS = {"artifact": "Homopolymer artifact",
          "genuine": "Genuine frameshift",
          "control": "Clean control"}


def fig_rho_vs_tract(per_locus, path):
    fig, ax = plt.subplots(figsize=(7, 4.5))
    rng = np.random.default_rng(0)
    for cls in ("control", "genuine", "artifact"):
        pts = [r for r in per_locus if r["locus_class"] == cls]
        if not pts:
            continue
        x = np.array([r.get("tract_len", 0) for r in pts], float)
        y = np.array([r["rho"] for r in pts], float)
        x = x + rng.uniform(-0.18, 0.18, len(x))     # jitter integer tract lengths
        ax.scatter(x, y, s=26, alpha=0.65, label=LABELS[cls],
                   color=COLORS[cls], edgecolors="none")
        # median trend by integer tract length
        xi = np.array([r.get("tract_len", 0) for r in pts])
        for L in np.unique(xi):
            m = np.median(y[xi == L])
            ax.plot([L - 0.35, L + 0.35], [m, m], color=COLORS[cls], lw=2.2, alpha=0.9)

    ax.axhline(0.05, color="k", ls=":", lw=1)
    ax.text(ax.get_xlim()[1], 0.052, "  rho = 0.05", va="bottom", ha="right",
            fontsize=8, color="k")
    ax.set_xlabel("Homopolymer tract length (bp)")
    ax.set_ylabel(r"Posterior residual mass  $\rho$")
    ax.set_title("Alignment uncertainty by tract length and locus class")
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print(f"wrote {path}")


def fig_distribution(rho, path):
    present = [c for c in ("artifact", "genuine", "control") if len(rho.get(c, [])) >= 3]
    if not present:
        print("skipping distribution figure: not enough loci")
        return
    fig, ax = plt.subplots(figsize=(6.5, 4))
    data = [np.asarray(rho[c], float) for c in present]
    bp = ax.boxplot(data, patch_artist=True, widths=0.55, showfliers=False,
                    medianprops=dict(color="k", lw=1.6))
    for patch, c in zip(bp["boxes"], present):
        patch.set_facecolor(COLORS[c]); patch.set_alpha(0.55); patch.set_edgecolor("none")
    rng = np.random.default_rng(1)
    for i, (c, d) in enumerate(zip(present, data), start=1):
        ax.scatter(rng.normal(i, 0.05, len(d)), d, s=14, color=COLORS[c],
                   alpha=0.5, edgecolors="none", zorder=3)
    ax.set_xticks(range(1, len(present) + 1))
    ax.set_xticklabels([LABELS[c] for c in present], fontsize=9)
    ax.set_ylabel(r"$\rho$")
    ax.set_title("Table III, as a distribution")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=200)
    plt.close(fig)
    print(f"wrote {path}")


def latex_table(summaries, path):
    rows = []
    for s in summaries:
        rows.append(
            f"{s['class']} & {s['median']:.4f} & "
            f"[{s['iqr_lo']:.4f}, {s['iqr_hi']:.4f}] & "
            f"[{s['ci_lo']:.4f}, {s['ci_hi']:.4f}] & {s['n']} \\\\")
    tex = r"""\begin{table}[t]
\centering
\caption{Posterior residual mass $\rho$ at artifact vs.\ genuine loci
(tests the Proposition~\ref{prop:shrinkage} precondition).
Intervals are BCa bootstrap, $10^4$ resamples.}
\label{tab:rho}
\begin{tabular}{lcccr}
\toprule
Locus class & Median $\rho$ & IQR & 95\% CI & $n$ \\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}
\end{table}
"""
    open(path, "w").write(tex)
    print(f"wrote {path}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--json", default="results/table3.json")
    p.add_argument("--outdir", default="results")
    a = p.parse_args()

    d = json.load(open(a.json))
    os.makedirs(a.outdir, exist_ok=True)

    per_locus = d.get("per_locus", [])
    if per_locus:
        fig_rho_vs_tract(per_locus, os.path.join(a.outdir, "fig_rho_vs_tract.png"))
    else:
        print("no per_locus records in json -- rerun 04_analyze_loci.py")
    fig_distribution(d.get("rho", {}), os.path.join(a.outdir, "fig_rho_distribution.png"))
    if d.get("table3"):
        latex_table(d["table3"], os.path.join(a.outdir, "table3.tex"))


if __name__ == "__main__":
    main()
