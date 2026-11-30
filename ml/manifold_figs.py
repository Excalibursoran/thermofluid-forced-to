"""G track figures, drawn only from results/manifold/*.json and *_arrays.npz.

    python manifold_figs.py        (any Python with numpy + matplotlib)

fig_g1_spectra      Q1  energy left outside the first i modes, pooled D-off vs D-on
fig_g2_offmanifold  Q2  residual to the full-order subspace by staleness, and
                        residual against the hold dp error at the same frames
fig_g3_ratios       Q2-Q5  the registered distance ratios against their thresholds
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.join(os.path.dirname(HERE), "results", "manifold")
PALETTE = {"blue_main": "#0F4D92", "blue_secondary": "#3775BA", "green_3": "#8BCF8B",
           "red_strong": "#B64342", "teal": "#42949E", "violet": "#9A4D8E", "neutral": "#CFCECE"}
plt.rcParams.update({"font.family": ["DejaVu Sans", "Arial", "sans-serif"], "font.size": 11,
                     "axes.linewidth": 1.4, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none"})


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(os.path.join(D, f"{name}.{ext}"), dpi=300, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)


def load():
    q5 = os.path.exists(os.path.join(D, "manifold_q5.json"))
    fn = "manifold_q5" if q5 else "manifold"
    return json.load(open(os.path.join(D, fn + ".json"), encoding="utf-8")), np.load(os.path.join(D, fn + "_arrays.npz"))


def fig1(A):
    fig, axes = plt.subplots(1, 3, figsize=(10.5, 3.1), sharey=True)
    for ax, (q, title) in zip(axes, (("rho", r"design $\rho$"), ("gJ", r"$\mathrm{d}J/\mathrm{d}\rho$"),
                                     ("gd", r"$\mathrm{d}\Delta p/\mathrm{d}\rho$"))):
        for name, lab, c in (("off", "full-order trajectories (D-off)", PALETTE["blue_main"]),
                             ("on", "skipping trajectories (D-on)", PALETTE["red_strong"])):
            s = A[f"spec_{name}_{q}_N0"]
            left = 1 - np.cumsum(s ** 2) / np.sum(s ** 2)
            i = np.arange(1, left.size + 1)
            ax.semilogy(i[:-1], left[:-1], color=c, lw=2, label=lab)
        ax.axhline(1e-3, color="0.45", lw=1, ls="--")
        ax.set_xlim(0, 120); ax.set_ylim(1e-5, 1)
        ax.set_title(title, fontsize=11); ax.set_xlabel("modes kept")
    axes[0].set_ylabel("energy not captured")
    axes[0].text(118, 1.3e-3, "99.9%", ha="right", va="bottom", fontsize=9, color="0.35")
    axes[0].legend(loc="upper right", fontsize=9)
    save(fig, "fig_g1_spectra")


def fig2(J, A):
    e_on, e_off, st, hd = A["q2_e_on_N0"], A["q2_e_off_N0"], A["q2_stale"], A["q2_holdDp"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.4), gridspec_kw={"width_ratios": [1, 1.25]})
    groups = [e_off] + [e_on[st == s] for s in (1, 2, 3)]
    bp = a.boxplot(groups, widths=0.55, showfliers=False, patch_artist=True, medianprops={"color": "k", "lw": 1.5})
    for patch, c in zip(bp["boxes"], [PALETTE["blue_main"], PALETTE["green_3"], PALETTE["teal"], PALETTE["violet"]]):
        patch.set_facecolor(c); patch.set_alpha(0.75)
    a.set_xticks([1, 2, 3, 4], ["full-order\n(held-out start)", "skipped\nstale 1", "skipped\nstale 2", "skipped\nstale 3"],
                 fontsize=9)
    a.set_yscale("log"); a.set_ylabel(r"residual to full-order subspace, $e(\rho)$")
    r2 = J["Q2"]["rho_N0"]["R2"]
    a.set_title(f"skipped states lie {r2:.1f}x farther out (median)", fontsize=10)
    cols = {1: PALETTE["green_3"], 2: PALETTE["teal"], 3: PALETTE["violet"]}
    for s in (1, 2, 3):
        m = st == s
        b.scatter(e_on[m], hd[m], s=7, alpha=0.5, color=cols[s], label=f"stale {s}", edgecolors="none")
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xlabel(r"residual $e(\rho)$"); b.set_ylabel("hold dp error (relative)")
    rho_s = J["Q2"]["rho_N0"]["spearman_holdDp"]
    b.set_title(f"Spearman {rho_s:.2f} (registered reading needs >= 0.5)", fontsize=10)
    b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    b.axhline(1e-3, color="0.45", lw=1, ls="--"); b.text(b.get_xlim()[0] * 1.1, 1.15e-3, "feasibility tolerance", fontsize=8, color="0.35")
    b.legend(loc="lower right", fontsize=8, markerscale=2)
    save(fig, "fig_g2_offmanifold")


def fig3(J):
    cats = [("Q2", "R2", "skipped vs\nfull-order", 2.0), ("Q3", "R3", "other starts vs\ninterpolation", 1.5),
            ("Q4", "R4", "$k_s/k_f$=10 vs\n$k_s/k_f$=3", 3.0)]
    if "Q5" in J:
        cats.append(("Q5", "R5", "network's own path\nvs offline test", 2.0))
    qs = [("rho", r"$\rho$", PALETTE["blue_main"]), ("gJ", r"$\mathrm{d}J/\mathrm{d}\rho$", PALETTE["green_3"]),
          ("gd", r"$\mathrm{d}\Delta p/\mathrm{d}\rho$", PALETTE["red_strong"])]
    fig, ax = plt.subplots(figsize=(8.6, 3.4))
    w = 0.25
    for j, (q, lab, c) in enumerate(qs):
        xs, ys = [], []
        for i, (Q, R, _, _) in enumerate(cats):
            key = f"{q}_N0"
            if key in J[Q]:
                xs.append(i + (j - 1) * w); ys.append(J[Q][key][R])
        bars = ax.bar(xs, ys, width=w, color=c, label=lab, edgecolor="k", lw=0.6)
        for x, y in zip(xs, ys):
            ax.text(x, y * 1.06, f"{y:.1f}", ha="center", va="bottom", fontsize=8, zorder=5,
                    bbox=dict(fc="white", ec="none", pad=0.6))
    for i, (_, _, _, thr) in enumerate(cats):
        ax.plot([i - 1.6 * w, i + 1.6 * w], [thr, thr], color="k", ls="--", lw=1.2)
    ax.axhline(1, color="0.6", lw=0.8)
    ax.set_xticks(range(len(cats)), [c[2] for c in cats], fontsize=9)
    ax.set_yscale("log"); ax.set_ylabel("median distance ratio")
    ax.legend(ncol=3, fontsize=9, loc="upper left")
    ax.set_title("dashed: registered reading threshold", fontsize=9, loc="right", color="0.35")
    save(fig, "fig_g3_ratios")


if __name__ == "__main__":
    J, A = load()
    fig1(A); fig2(J, A); fig3(J)
    print("figures written to", D)
