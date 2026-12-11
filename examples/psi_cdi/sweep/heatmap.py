"""heatmap.py: the (eps/H, gamma/u_max) heatmaps of the 1D prediction and of the Neko sweeps, in post/style.py.

usage: heatmap.py predict [N]                                    -> figs/prediction_N<N>_{bounded,error}.*
       heatmap.py sweep <results.csv> <tag> [case] [--label TEXT] -> <csv dir>/figs/<tag>_<case>_{bounded,shape,more}.*

Every map prints its value in each cell; files are .png, .pdf and .svg.
predict: the surrogate's worst violation (with Mirjalili's bound) and its E_1 (surrogate_map_N<N>.npz, default 5).
sweep:   per case in the csv (or only [case]: zalesak | drop), repeat cells (rep = 1) left out:
         bounded  the worst violation of [0, 1] in classes, with Mirjalili, Ivey & Mani (2020), eps/dx >= (1/gamma
                  + 1)/2 at dx = H/N, and the 1D surrogate's worst = 1e-6 contour
         shape    the shape error E_s
         more     the secondary measures: E_r, |E_v| (left uncoloured when every value is below EV_ROUNDOFF) and
                  d_mean/H, the mean distance of the phi = 0.5 contour from the exact shape
         In shape and more, a corner mark flags an unbounded cell (worst > 1e-6).
         --label goes in brackets after the title (e.g. "old-code pilot").

A cell that did not reach T reads "div." (hatched) when its status is diverged, or when it stopped early with worst
> DIV_WORST (measure_sweep writes inf for a non-finite log line); otherwise "stopped", or "no data" without a log.
"""
import sys, os, csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from post import style  # noqa: E402

style.setup()
PALETTE = style.PALETTE
INK = PALETTE["text"]
CASE = {"zalesak": "Zalesak's disk", "drop": "translating drop"}

W_EDGES = [1e-12, 1e-6, 1e-3]          # boundedness classes: 0 | round-off | <= 1e-3 | worse
W_LABELS = ["$<10^{-12}$", "$10^{-12}$–$10^{-6}$", "$10^{-6}$–$10^{-3}$", "$>10^{-3}$"]
W_COLS = [style.cmap("kth_warm")(v) for v in (0.0, 0.35, 0.7, 1.0)]
DIV_COL, DIV_EDGE = "#3A000C", "#8A4050"
STOP_COL = "#D9D9D9"
NEUTRAL = "#F2F2F2"
ERR_CMAP = style.cmap("kth_blues")
BOUND = 1e-6                            # bounded: worst overshoot <= 1e-6
DIV_WORST = 0.5                         # a run that stopped early with worst above this blew up
EV_ROUNDOFF = 1e-9                      # |E_v| below this everywhere: round-off, not coloured
MIR = dict(color=INK, ls=(0, (5, 3)), lw=1.4)
PRED = dict(color=INK, ls=":", lw=1.4)


def edges(v):
    lv = np.log(v)
    d = np.diff(lv)
    return np.exp(np.concatenate(([lv[0] - d[0] / 2], (lv[:-1] + lv[1:]) / 2, [lv[-1] + d[-1] / 2])))


def short(v):
    if v <= 1e-12:
        return "0"
    m, e = f"{v:.1e}".split("e")
    return f"{m}e{int(e)}"


def axes(ax, x, y, title, ylabel=True):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(x, [f"{v:.3g}" for v in x])
    ax.set_yticks(y, [f"{v:.3g}" for v in y])
    ax.minorticks_off()
    ax.set_xlim(edges(x)[0], edges(x)[-1])
    ax.set_ylim(edges(y)[0], edges(y)[-1])
    ax.set_xlabel("$\\gamma/u_{\\max}$")
    if ylabel:
        ax.set_ylabel("$\\varepsilon/H$")
    ax.set_title(title, fontsize=13, loc="left")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def cell_text(ax, xx, yy, s, dark):
    ax.text(xx, yy, s, ha="center", va="center", fontsize=9, color="white" if dark else INK, zorder=3)


def fail_cells(ax, x, y, fail):
    ex, ey = edges(x), edges(y)
    for (i, j), kind in fail.items():
        div = kind == "div."
        ax.fill_between([ex[j], ex[j + 1]], ey[i], ey[i + 1], color=DIV_COL if div else STOP_COL,
                        hatch="xx" if div else None, edgecolor=DIV_EDGE, lw=0, zorder=1)
        cell_text(ax, x[j], y[i], kind, div)


def unbounded_marks(ax, x, y, W):
    ex, ey = np.log(edges(x)), np.log(edges(y))
    for i in range(len(y)):
        for j in range(len(x)):
            if np.isfinite(W[i, j]) and W[i, j] > BOUND:
                dx, dy = 0.2 * (ex[j + 1] - ex[j]), 0.2 * (ey[i + 1] - ey[i])
                ax.fill(np.exp([ex[j + 1], ex[j + 1] - dx, ex[j + 1]]), np.exp([ey[i + 1], ey[i + 1], ey[i + 1] - dy]),
                        color=W_COLS[3], lw=0, zorder=3)


def bound_map(fig, ax, x, y, W, fail):
    cls = np.digitize(np.where(np.isfinite(W), W, 1e30), W_EDGES)
    pc = ax.pcolormesh(edges(x), edges(y), np.ma.masked_where(~np.isfinite(W), cls), cmap=ListedColormap(W_COLS),
                       norm=BoundaryNorm(np.arange(-0.5, 4.5), 4), edgecolors="white", linewidth=1.5)
    for i, yy in enumerate(y):
        for j, xx in enumerate(x):
            if np.isfinite(W[i, j]):
                cell_text(ax, xx, yy, short(W[i, j]), cls[i, j] >= 2)
    fail_cells(ax, x, y, fail)
    cb = fig.colorbar(pc, ax=ax, ticks=range(4), pad=0.02, shrink=0.85)
    cb.ax.set_yticklabels(W_LABELS, fontsize=9)
    cb.outline.set_visible(False)


def error_map(ax, x, y, Z, fail, neutral=False):
    fin = Z[np.isfinite(Z) & (Z > 0)]
    norm = LogNorm(fin.min() / 1.3, fin.max() * 1.3) if fin.size else LogNorm(1e-12, 1.0)
    Zc = np.where(np.isfinite(Z), np.maximum(Z, norm.vmin), np.nan)      # a zero takes the lightest colour
    if neutral:
        ax.pcolormesh(edges(x), edges(y), np.ma.masked_invalid(Zc) * 0, cmap=ListedColormap([NEUTRAL]),
                      edgecolors="white", linewidth=1.5)
    else:
        ax.pcolormesh(edges(x), edges(y), np.ma.masked_invalid(Zc), norm=norm, cmap=ERR_CMAP,
                      edgecolors="white", linewidth=1.5)
    for i, yy in enumerate(y):
        for j, xx in enumerate(x):
            if np.isfinite(Z[i, j]):
                cell_text(ax, xx, yy, short(Z[i, j]), not neutral and norm(Zc[i, j]) > 0.55)
    fail_cells(ax, x, y, fail)


def save(fig, name, out):
    print("wrote", style.save(fig, name, out))
    plt.close(fig)


def predict(n):
    S = dict(np.load(os.path.join(HERE, f"surrogate_map_N{n}.npz")))
    n = int(S["N"])
    x, y, out = S["gamma"], S["xi_h"], os.path.join(HERE, "figs")
    fig, ax = plt.subplots(figsize=(8.6, 6.6))
    bound_map(fig, ax, x, y, S["worst"], {})
    g = np.geomspace(edges(x)[0], edges(x)[-1], 200)
    ax.plot(g, (1 / g + 1) / (2 * n), **MIR)
    axes(ax, x, y, f"1D prediction, $N={n}$: worst overshoot")
    ax.legend([Line2D([], [], **MIR)], ["Mirjalili et al. (2020)"], loc="upper center", bbox_to_anchor=(0.5, -0.12),
              frameon=False, fontsize=10)
    fig.tight_layout()
    save(fig, f"prediction_N{n}_bounded", out)
    fig, ax = plt.subplots(figsize=(7.6, 6.2))
    error_map(ax, x, y, S["E1"], {})
    axes(ax, x, y, f"1D prediction, $N={n}$: $E_1$ at $t=1$")
    fig.tight_layout()
    save(fig, f"prediction_N{n}_error", out)


def num(r, k):
    v = r.get(k, "")
    return float(v) if v not in ("", "nan", None) else np.nan


def sweep_case(rows, case, tag, label, out):
    n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
    x = np.array(sorted({float(r["gamma"]) for r in rows}))
    y = np.array(sorted({float(r["xi_h"]) for r in rows}))
    W, Er, Es, Ev, D = (np.full((len(y), len(x)), np.nan) for _ in range(5))
    fail = {}
    for r in rows:
        ij = (list(y).index(float(r["xi_h"])), list(x).index(float(r["gamma"])))
        w = num(r, "worst")
        if r.get("status", "ok") != "ok":
            div = r["status"] == "diverged" or w > DIV_WORST            # inf > DIV_WORST; nan (no log) is not
            fail[ij] = "div." if div else "stopped" if np.isfinite(num(r, "t_log")) else "no data"
            continue
        W[ij], Er[ij], Es[ij], Ev[ij], D[ij] = w, num(r, "E_r"), num(r, "E_s"), abs(num(r, "E_v")), num(r, "d_mean")
    head = f"{CASE.get(case, case)}, $N={n}$" + (f" ({label})" if label else "")
    stem = f"{tag}_{case}"
    unb = [Patch(color=W_COLS[3])], ["overshoot $>10^{-6}$"]

    fig, ax = plt.subplots(figsize=(8.6, 6.6))
    bound_map(fig, ax, x, y, W, fail)
    g = np.geomspace(edges(x)[0], edges(x)[-1], 200)
    ax.plot(g, (1 / g + 1) / (2 * n), **MIR)
    h, l = [Line2D([], [], **MIR)], ["Mirjalili et al. (2020)"]
    sp = os.path.join(HERE, f"surrogate_map_N{n}.npz")
    if os.path.exists(sp):
        S = dict(np.load(sp))
        ax.contour(S["gamma"], S["xi_h"], np.log10(np.maximum(S["worst"], 1e-18)), levels=[-6], colors=[INK],
                   linewidths=PRED["lw"], linestyles=PRED["ls"], zorder=5)
        h.append(Line2D([], [], **PRED))
        l.append("1D prediction")
    axes(ax, x, y, f"{head}: worst overshoot")
    ax.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, frameon=False, fontsize=10)
    fig.tight_layout()
    save(fig, f"{stem}_bounded", out)

    fig, ax = plt.subplots(figsize=(7.6, 6.6))
    error_map(ax, x, y, Es, fail)
    unbounded_marks(ax, x, y, W)
    axes(ax, x, y, f"{head}: shape error $E_s$")
    ax.legend(*unb, loc="upper center", bbox_to_anchor=(0.5, -0.12), frameon=False, fontsize=10)
    fig.tight_layout()
    save(fig, f"{stem}_shape", out)

    fig, axs = plt.subplots(1, 3, figsize=(18, 6.4), gridspec_kw=dict(wspace=0.18))
    fin = Ev[np.isfinite(Ev)]
    for k, (Z, t) in enumerate([(Er, "$E_r$"), (Ev, "$|E_v|$"), (D, "$d_{\\mathrm{mean}}/H$")]):
        error_map(axs[k], x, y, Z, fail, neutral=k == 1 and fin.size and fin.max() < EV_ROUNDOFF)
        unbounded_marks(axs[k], x, y, W)
        axes(axs[k], x, y, t, ylabel=k == 0)
    fig.suptitle(head, fontsize=14, x=0.01, y=0.97, ha="left")
    fig.legend(*unb, loc="lower center", frameon=False, fontsize=10)
    fig.subplots_adjust(top=0.85, bottom=0.2, left=0.05, right=0.99)
    save(fig, f"{stem}_more", out)


def sweep(fn, tag, case=None, label=None):
    rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "")]
    cases = sorted({r["case"] for r in rows}) if case is None else [case]
    if not rows or not all(any(r["case"] == c for r in rows) for c in cases):
        sys.exit(f"{fn}: no rows for {cases}")
    for c in cases:
        sweep_case([r for r in rows if r["case"] == c], c, tag, label,
                   os.path.join(os.path.dirname(os.path.abspath(fn)), "figs"))


if __name__ == "__main__":
    args = sys.argv[1:]
    label = None
    if "--label" in args:
        k = args.index("--label")
        label = args[k + 1]
        del args[k:k + 2]
    if args and args[0] == "predict":
        predict(int(args[1]) if len(args) > 1 else 5)
    elif args and args[0] == "sweep" and len(args) >= 3:
        sweep(args[1], args[2], args[3] if len(args) > 3 else None, label)
    else:
        sys.exit(__doc__)
