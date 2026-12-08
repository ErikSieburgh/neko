"""heatmap.py: the (eps/H, gamma/u_max) heatmaps of the 1D prediction and of the Neko sweeps, in post/style.py.

usage: heatmap.py predict [N]                     -> ./figs/prediction.{pdf,svg,png} (surrogate_map_N<N>.npz)
       heatmap.py sweep <results.csv> <tag> [case] -> <results dir>/figs/<tag>_heatmaps.{pdf,svg,png}: the worst
                                                     violation, E_s and the contour distance d_mean/H per cell, log
                                                     axes, the predicted 1e-6 boundary and Mirjalili's bound overlaid;
                                                     [case] (zalesak | drop) is required when the csv holds both

The predicted boundary is the surrogate's worst-violation = 1e-6 contour, drawn in log(eps/H)-log(gamma) space.
Mirjalili, Ivey & Mani (2020): eps/dx >= (1/gamma + 1)/2, with dx = H/N, so eps/H >= (1/gamma + 1)/(2N).
"""
import sys, os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.colors import BoundaryNorm, ListedColormap

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from post import style  # noqa: E402

style.setup()
PALETTE = style.PALETTE
FIGS = "figs"           # predict: ./figs; sweep: next to the results csv
N = 5                   # set from the data: results.csv (xi / xi_h) or surrogate_map_N<N>.npz
INK, GUIDE = PALETTE["text"], PALETTE["guide"]

# Boundedness in ordered classes, one hue light -> dark (kth_warm); diverged is a darker step, hatched.
W_EDGES = [0, 1e-12, 1e-6, 1e-3, 1e30]
W_LABELS = ["$<10^{-12}$ (0)", "$10^{-12}$–$10^{-6}$", "$10^{-6}$–$10^{-3}$", "$>10^{-3}$"]
W_COLS = [style.cmap("kth_warm")(v) for v in (0.0, 0.35, 0.7, 1.0)]
DIV_COL = "#3A000C"
ERR_CMAP = style.cmap("kth_blues")
BOUND = 1e-6            # the "bounded" threshold: worst overshoot <= 1e-6


def edges(v):
    lv = np.log(v)
    d = np.diff(lv)
    e = np.concatenate(([lv[0] - d[0] / 2], (lv[:-1] + lv[1:]) / 2, [lv[-1] + d[-1] / 2]))
    return np.exp(e)


def short(v):
    if not np.isfinite(v):
        return "div."
    if v <= 1e-12:
        return "0"
    m, e = f"{v:.1e}".split("e")
    return f"{m}e{int(e)}"


def bounded_outline(ax, x, y, W, label):
    """Thick line along the cell edges that separate worst <= BOUND from the rest."""
    ex, ey = edges(x), edges(y)
    ok = np.isfinite(W) & (W <= BOUND)
    segs = []
    for i in range(len(y)):
        for j in range(len(x)):
            if not ok[i, j]:
                continue
            if i > 0 and not ok[i - 1, j]:
                segs.append(((ex[j], ex[j + 1]), (ey[i], ey[i])))
            if j > 0 and not ok[i, j - 1]:
                segs.append(((ex[j], ex[j]), (ey[i], ey[i + 1])))
    for k, (sx, sy) in enumerate(segs):
        ax.plot(sx, sy, color=PALETTE["interface"], lw=3.2, solid_capstyle="projecting", zorder=4,
                label=label if k == 0 else None)


def mirjalili(ax, x, y):
    g = np.geomspace(edges(x)[0], edges(x)[-1], 200)
    e = (1 / g + 1) / (2 * N)
    ax.plot(g, e, color=INK, ls=(0, (5, 3)), lw=1.4, zorder=5,
            label="Mirjalili et al. (2020) bound, $\\Delta x=H/N$")


def axes(ax, x, y, title):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(x, [f"{v:.3g}" for v in x])
    ax.set_yticks(y, [f"{v:.3g}\n($\\xi$={N * v:.2g})" for v in y])
    ax.minorticks_off()
    ax.set_xlim(edges(x)[0], edges(x)[-1])
    ax.set_ylim(edges(y)[0], edges(y)[-1])
    ax.set_xlabel("compression strength  $\\gamma/u_{\\max}$")
    ax.set_ylabel("interface width  $\\varepsilon/H$")
    ax.set_title(title, fontsize=11.5, loc="left")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def bound_panel(ax, x, y, W, title):
    ex, ey = edges(x), edges(y)
    cls = np.digitize(np.where(np.isfinite(W), W, 1e30), W_EDGES[1:-1])
    cmap = ListedColormap(W_COLS)
    pc = ax.pcolormesh(ex, ey, np.ma.masked_where(~np.isfinite(W), cls), cmap=cmap,
                       norm=BoundaryNorm(np.arange(-0.5, 4.5), 4), edgecolors="white", linewidth=1.5)
    for i, yy in enumerate(y):
        for j, xx in enumerate(x):
            if not np.isfinite(W[i, j]):
                ax.fill_between([ex[j], ex[j + 1]], ey[i], ey[i + 1], color=DIV_COL, hatch="xx", edgecolor="#8A4050",
                                lw=0, zorder=1)
            ax.text(xx, yy, short(W[i, j]), ha="center", va="center", fontsize=8,
                    color="white" if (not np.isfinite(W[i, j]) or cls[i, j] >= 2) else INK, zorder=3)
    axes(ax, x, y, title)
    cb = plt.colorbar(pc, ax=ax, shrink=0.8, ticks=range(4), pad=0.02)
    cb.ax.set_yticklabels(W_LABELS, fontsize=8)
    cb.outline.set_visible(False)
    cb.set_label("worst overshoot of $\\phi$ outside $[0,1]$", fontsize=9)


def error_panel(ax, x, y, Z, title, cblabel):
    fin = Z[np.isfinite(Z) & (Z > 0)]
    vmin, vmax = (fin.min() / 1.3, fin.max() * 1.3) if fin.size else (1e-12, 1.0)
    norm = LogNorm(vmin, vmax)
    pc = ax.pcolormesh(edges(x), edges(y), np.ma.masked_invalid(Z), norm=norm, cmap=ERR_CMAP,
                       edgecolors="white", linewidth=1.5)
    ex, ey = edges(x), edges(y)
    for i, yy in enumerate(y):
        for j, xx in enumerate(x):
            v = Z[i, j]
            if not np.isfinite(v):
                ax.fill_between([ex[j], ex[j + 1]], ey[i], ey[i + 1], color=DIV_COL, hatch="xx", edgecolor="#8A4050",
                                lw=0, zorder=1)
            dark = np.isfinite(v) and v > 0 and norm(v) > 0.55
            ax.text(xx, yy, short(v), ha="center", va="center", fontsize=8, color="white" if dark or not
                    np.isfinite(v) else INK, zorder=3)
    axes(ax, x, y, title)
    cb = plt.colorbar(pc, ax=ax, shrink=0.8, pad=0.02)
    cb.outline.set_visible(False)
    cb.set_label(cblabel, fontsize=9)


def finish(fig, axs, title, sub, name):
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=len(l), frameon=False, fontsize=9, bbox_to_anchor=(0.5, -0.01))
    fig.suptitle(title, fontsize=13, x=0.01, ha="left", y=1.0)
    fig.text(0.01, 0.935, sub, fontsize=9, color="#6B6B6B", ha="left")
    print("wrote", style.save(fig, name, FIGS))


def predict():
    global N
    S = dict(np.load(os.path.join(HERE, f"surrogate_map_N{sys.argv[2] if len(sys.argv) > 2 else 5}.npz")))
    N = int(S["N"])
    x, y = S["gamma"], S["xi_h"]
    fig, axs = plt.subplots(1, 2, figsize=(15, 6.2), gridspec_kw=dict(wspace=0.55))
    fig.subplots_adjust(top=0.84, bottom=0.2)
    bound_panel(axs[0], x, y, S["worst"], "Does $\\phi$ stay in $[0,1]$?")
    error_panel(axs[1], x, y, S["E1"], "How far is $\\phi$ from the exact profile?",
                "$E_1=\\|\\phi-\\phi_e\\|_1/\\|\\phi_e\\|_1$ at $t=1$")
    for ax in axs:
        bounded_outline(ax, x, y, S["worst"], "bounded: overshoot $\\leq10^{-6}$ (above and right of the line)")
        mirjalili(ax, x, y)
    finish(fig, axs, f"1D prediction for the $N={N}$ sweep: a flat interface carried once around a periodic domain",
           f"Neko's CDI step for $\\phi$ in 1D (GLL $N={N}$, $H=1/50$, exact $\\psi$-normal), "
           f"$\\Delta t={float(S['dt']):.2e}$ in every cell; no curvature and no strain, so it predicts boundedness, "
           "not shape error.", "prediction")


def sweep(fn, tag, case=None):
    global N, FIGS
    FIGS = os.path.join(os.path.dirname(os.path.abspath(fn)), "figs")
    rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "") and case in (None, r["case"])]
    if len({r["case"] for r in rows}) != 1:
        sys.exit(f"{fn}: cases {sorted({r['case'] for r in rows})}; name one (zalesak | drop)")
    N = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
    x = np.array(sorted({float(r["gamma"]) for r in rows}))
    y = np.array(sorted({float(r["xi_h"]) for r in rows}))
    Es = np.full((len(y), len(x)), np.nan)
    W = np.full((len(y), len(x)), np.nan)
    D = np.full((len(y), len(x)), np.nan)
    for r in rows:
        i, j = list(y).index(float(r["xi_h"])), list(x).index(float(r["gamma"]))
        Es[i, j] = float(r["E_s"]) if r["E_s"] not in ("", "nan") else np.nan
        W[i, j] = float(r["worst"]) if r["worst"] not in ("", "nan") else np.nan
        D[i, j] = float(r["d_mean"]) if r.get("d_mean", "") not in ("", "nan") else np.nan
        if r.get("status") in ("diverged", "incomplete"):
            W[i, j] = np.nan
    fig, axs = plt.subplots(1, 3, figsize=(22, 6.2), gridspec_kw=dict(wspace=0.6))
    fig.subplots_adjust(top=0.84, bottom=0.2)
    bound_panel(axs[0], x, y, W, "Does $\\phi$ stay in $[0,1]$?")
    error_panel(axs[1], x, y, Es, "Shape error $E_s$ (counts GLL nodes)", "$E_s$ at the end time")
    error_panel(axs[2], x, y, D, "How far is the $\\phi=0.5$ contour from the exact shape?",
                "mean contour distance / $H$ at the end time")
    sp = os.path.join(HERE, f"surrogate_map_N{N}.npz")
    for ax in axs:
        bounded_outline(ax, x, y, W, "measured: overshoot $\\leq10^{-6}$")
        mirjalili(ax, x, y)
    if os.path.exists(sp):
        S = dict(np.load(sp))
        for ax in axs:
            ax.contour(S["gamma"], S["xi_h"], np.log10(np.maximum(S["worst"], 1e-18)), levels=[-6],
                       colors=[INK], linewidths=1.2, linestyles=":", zorder=5)
        axs[0].plot([], [], color=INK, lw=1.2, ls=":", label="1D prediction: overshoot $=10^{-6}$")
    finish(fig, axs, f"{tag}: the $(\\varepsilon/H,\\gamma/u_{{\\max}})$ map at $N={N}$",
           "Hatched: diverged. Every cell is one Neko run; values are at the end time (boundedness: worst over the run).",
           f"{tag}_heatmaps")
    return fig


if __name__ == "__main__":
    if sys.argv[1] == "predict":
        predict()
    else:
        sweep(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
