#!/usr/bin/env python3
"""
make_figures.py -- draw the figures of Paper A from the frozen CSV files.

Writes paper/figures/fig1_decoupling.pdf and paper/figures/fig2_gap.pdf.
Requires NumPy and Matplotlib.
Run from the repository root:  python3 -B paper/scripts/make_figures.py
"""
import csv
import math
import os

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
DATA = os.path.join(ROOT, "data")
FIG = os.path.join(ROOT, "paper", "figures")

# Categorical slots in fixed order (validated colour-blind-safe palette).
C1, C2, C3, C4 = "#257de0", "#f47230", "#00b894", "#f2a600"
INK, INK2 = "#191919", "#666666"
SEQ = matplotlib.colors.LinearSegmentedColormap.from_list("seq_blue", ["#cce3fd", "#519ced", "#1b64be", "#0e3d7e"])
QUARTILES = [(0.0, 0.25), (0.25, 0.5), (0.5, 0.75), (0.75, 1.0 + 1e-12)]

plt.rcParams.update({
    "font.size": 9, "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2,
    "ytick.color": INK2, "axes.spines.top": False, "axes.spines.right": False,
    "pdf.fonttype": 42, "legend.frameon": False,
})


def load():
    rows = list(csv.DictReader(open(os.path.join(DATA, "decomposition_3terms_169.csv"), encoding="utf-8")))
    g = lambda k, t=float: np.array([t(r[k]) for r in rows])
    return dict(u=g("u"), x=g("ln_ab_over_lnc"), q=g("q"), sigma=g("sigma"), c=g("c"),
                d_c0=g("d_c0"), d_2ad=g("d_2ad"), d_bord=g("d_bord"), f2=g("f2", int))


def fig1(D):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.0))
    ax = axes[0]
    xs = np.linspace(0.95, 2.0, 50)
    ax.plot(xs, 2 * (1 + xs), color=INK2, lw=1.0, ls="--", zorder=1)
    ax.text(1.93, 2 * (1 + 1.93) + 0.12, r"$2(1+x)$", ha="right", va="bottom", color=INK2, fontsize=8)
    style = [(0, C3, "o", r"$f_2=0$"), (1, C1, "o", r"$f_2=1$"), (3, C2, "D", r"$f_2=3$"), (5, C4, "s", r"$f_2=5$")]
    for f, col, mk, lab in style:
        m = D["f2"] == f
        ax.scatter(D["x"][m], (D["sigma"] / D["q"])[m], s=14, color=col, marker=mk, edgecolor="white",
                   linewidth=0.5, label=lab, zorder=2)
    ax.set_xlabel(r"$x=\ln(ab)/\ln c$")
    ax.set_ylabel(r"$\sigma/q$")
    ax.set_title("(a) $\\sigma/q$ against $x$", loc="left", fontsize=9)
    ax.legend(loc="upper left", fontsize=7.5, handletextpad=0.2)

    ax = axes[1]
    sc = ax.scatter(D["q"], D["sigma"], c=D["u"], cmap=SEQ, vmin=0.0, vmax=1.0, s=14,
                    edgecolor=INK2, linewidth=0.3)
    ax.axhline(6.0, color=INK2, lw=0.8, ls=":")
    ax.text(1.57, 6.05, r"$\sigma=6$", ha="right", va="bottom", fontsize=8, color=INK2)
    cb = fig.colorbar(sc, ax=ax, fraction=0.05, pad=0.02)
    cb.set_label(r"$u=(b-a)/c$")
    cb.outline.set_visible(False)
    for tag, (a, b, c), dx, dy in (("1+4374=4375", (1, 4374, 4375), -0.22, -0.55),
                                   ("625+2048=2673", (625, 2048, 2673), -0.27, -0.05)):
        i = int(np.where((D["c"] == c) & (np.isclose(D["u"], (b - a) / c)))[0][0])
        ax.annotate(tag, xy=(D["q"][i], D["sigma"][i]), xytext=(D["q"][i] + dx, D["sigma"][i] + dy),
                    fontsize=7.5, color=INK, arrowprops=dict(arrowstyle="-", color=INK2, lw=0.6))
    ax.set_xlabel(r"abc quality $q$")
    ax.set_ylabel(r"Szpiro ratio $\sigma$")
    ax.set_title("(b) $\\sigma$ against $q$", loc="left", fontsize=9)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig1_decoupling.pdf"))
    plt.close(fig)


def fig2(D):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
    groups = [
        ([D["f2"] == f for f in (0, 1, 3, 5)], [r"$f_2=0$", r"$f_2=1$", r"$f_2=3$", r"$f_2=5$"], "(a) by conductor exponent at 2"),
        ([(D["u"] >= lo) & (D["u"] < hi) for lo, hi in QUARTILES], ["Q1", "Q2", "Q3", "Q4"], "(b) by radial quartile of $u$"),
    ]
    comps = [("d_c0", C1, r"$\Delta_{c_0}$"), ("d_2ad", C2, r"$\Delta_{2\text{-ad}}$"), ("d_bord", C3, r"$\Delta_{\mathrm{edge}}$")]
    for ax, (masks, labels, title) in zip(axes, groups):
        x = np.arange(len(masks))
        bottom = np.zeros(len(masks))
        for key, col, lab in comps:
            vals = np.array([-D[key][m].mean() for m in masks])
            ax.bar(x, vals, bottom=bottom, width=0.6, color=col, edgecolor="white", linewidth=1.0, label=lab)
            bottom += vals
        for i, m in enumerate(masks):
            ax.text(x[i], bottom[i] + 0.012, f"{bottom[i]:.3f}\n(n={int(m.sum())})", ha="center", va="bottom", fontsize=7, color=INK)
        ax.set_xticks(x)
        ax.set_xticklabels(labels)
        ax.set_title(title, loc="left", fontsize=9)
        ax.set_ylim(0, 0.85)
    axes[0].set_ylabel(r"mean of $q-2h_F/\ln N$")
    axes[0].legend(loc="upper left", fontsize=7.5, ncol=3, handlelength=1.0, columnspacing=0.8)
    fig.tight_layout()
    fig.savefig(os.path.join(FIG, "fig2_gap.pdf"))
    plt.close(fig)


def main():
    os.makedirs(FIG, exist_ok=True)
    D = load()
    fig1(D)
    fig2(D)
    print(f"[OK] figures written to {FIG}")


if __name__ == "__main__":
    main()
