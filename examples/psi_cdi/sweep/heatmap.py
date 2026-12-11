"""heatmap.py: the (eps/H, gamma/u_max) heatmaps of the 1D prediction and of the Neko sweeps, in post/style.py.

usage: heatmap.py predict [N]                                    -> figs/prediction_N<N>.{pdf,svg,png}
       heatmap.py sweep <results.csv> <tag> [case] [--note TEXT] -> <csv dir>/figs/<tag>_<case>_heatmaps.{pdf,svg,png}

predict: the surrogate's worst violation and E_1 (surrogate_map_N<N>.npz, default N = 5).
sweep:   one figure per case in the csv (or only [case]: zalesak | drop); repeat cells (rep = 1) left out. Panels:
         the worst violation of [0, 1], then E_r, E_s, |E_v| (Saini & Tomboulides' three) and the contour distance
         d_mean/H. --note puts a line under the title (e.g. what code the cells ran).

Every cell prints its value. The boundedness panel colours the worst in classes and carries the two predictions:
Mirjalili, Ivey & Mani (2020), eps/dx >= (1/gamma + 1)/2 with dx = H/N, and the 1D surrogate's worst = 1e-6
contour. In the error panels a corner mark flags an unbounded cell (worst > 1e-6).

A cell that did not reach T is "div." (hatched) when its status is diverged, or when it stopped early with worst >
DIV_WORST (phi left [0, 1] by half its range; measure_sweep writes inf for a non-finite log line); otherwise
"stopped", or "no data" without a log (grey). The time shown is that of the last `bnd` line.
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
INK, MUTED = PALETTE["text"], "#6B6B6B"
CASE = {"zalesak": "Zalesak's disk, one rotation", "drop": "translating drop, one diagonal period"}

W_EDGES = [1e-12, 1e-6, 1e-3]          # boundedness classes: 0 | round-off | <= 1e-3 | worse
W_LABELS = ["$<10^{-12}$", "$10^{-12}$–$10^{-6}$", "$10^{-6}$–$10^{-3}$", "$>10^{-3}$"]
W_COLS = [style.cmap("kth_warm")(v) for v in (0.0, 0.35, 0.7, 1.0)]
DIV_COL, DIV_EDGE = "#3A000C", "#8A4050"
STOP_COL = "#D9D9D9"
ERR_CMAP = style.cmap("kth_blues")
BOUND = 1e-6                            # bounded: worst overshoot <= 1e-6
DIV_WORST = 0.5                         # a run that stopped early with worst above this blew up


def edges(v):
    lv = np.log(v)
    d = np.diff(lv)
    return np.exp(np.concatenate(([lv[0] - d[0] / 2], (lv[:-1] + lv[1:]) / 2, [lv[-1] + d[-1] / 2])))


def short(v):
    if v <= 1e-12:
        return "0"
    m, e = f"{v:.1e}".split("e")
    return f"{m}e{int(e)}"


def axes(ax, x, y, title, xlabel=True, ylabel=True):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(x, [f"{v:.3g}" for v in x])
    ax.set_yticks(y, [f"{v:.3g}" for v in y])
    ax.minorticks_off()
    ax.set_xlim(edges(x)[0], edges(x)[-1])
    ax.set_ylim(edges(y)[0], edges(y)[-1])
    if xlabel:
        ax.set_xlabel("$\\gamma/u_{\\max}$")
    if ylabel:
        ax.set_ylabel("$\\varepsilon/H$")
    ax.set_title(title, fontsize=12, loc="left")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def cell_text(ax, xx, yy, s, dark):
    ax.text(xx, yy, s, ha="center", va="center", fontsize=9, color="white" if dark else INK, zorder=3)


def fail_cells(ax, x, y, fail):
    ex, ey = edges(x), edges(y)
    for (i, j), (kind, t) in fail.items():
        div = kind == "div."
        ax.fill_between([ex[j], ex[j + 1]], ey[i], ey[i + 1], color=DIV_COL if div else STOP_COL,
                        hatch="xx" if div else None, edgecolor=DIV_EDGE, lw=0, zorder=1)
        cell_text(ax, x[j], y[i], kind if t is None else f"{kind}\n$t$={t:.2f}", div)


def unbounded_marks(ax, x, y, W):
    ex, ey = np.log(edges(x)), np.log(edges(y))
    for i in range(len(y)):
        for j in range(len(x)):
            if np.isfinite(W[i, j]) and W[i, j] > BOUND:
                dx, dy = 0.2 * (ex[j + 1] - ex[j]), 0.2 * (ey[i + 1] - ey[i])
                ax.fill(np.exp([ex[j + 1], ex[j + 1] - dx, ex[j + 1]]), np.exp([ey[i + 1], ey[i + 1], ey[i + 1] - dy]),
                        color=W_COLS[3], lw=0, zorder=3)


def predictions(ax, x, n, S):
    """Mirjalili's bound and, if given, the 1D surrogate's worst = 1e-6 contour."""
    g = np.geomspace(edges(x)[0], edges(x)[-1], 200)
    ax.plot(g, (1 / g + 1) / (2 * n), color=INK, ls=(0, (5, 3)), lw=1.4, zorder=5)
    if S is not None:
        ax.contour(S["gamma"], S["xi_h"], np.log10(np.maximum(S["worst"], 1e-18)), levels=[-6],
                   colors=[INK], linewidths=1.4, linestyles=":", zorder=5)


def bound_panel(ax, x, y, W, fail, **kw):
    cls = np.digitize(np.where(np.isfinite(W), W, 1e30), W_EDGES)
    ax.pcolormesh(edges(x), edges(y), np.ma.masked_where(~np.isfinite(W), cls), cmap=ListedColormap(W_COLS),
                       norm=BoundaryNorm(np.arange(-0.5, 4.5), 4), edgecolors="white", linewidth=1.5)
    for i, yy in enumerate(y):
        for j, xx in enumerate(x):
            if np.isfinite(W[i, j]):
                cell_text(ax, xx, yy, short(W[i, j]), cls[i, j] >= 2)
    fail_cells(ax, x, y, fail)
    axes(ax, x, y, "worst overshoot of $\\phi$ outside $[0,1]$", **kw)


def class_handles():
    return [Patch(color=c) for c in W_COLS], [f"overshoot {s}" for s in W_LABELS]


def error_panel(ax, x, y, Z, title, fail, **kw):
    fin = Z[np.isfinite(Z) & (Z > 0)]
    norm = LogNorm(fin.min() / 1.3, fin.max() * 1.3) if fin.size else LogNorm(1e-12, 1.0)
    Zc = np.where(np.isfinite(Z), np.maximum(Z, norm.vmin), np.nan)      # a zero takes the lightest colour
    ax.pcolormesh(edges(x), edges(y), np.ma.masked_invalid(Zc), norm=norm, cmap=ERR_CMAP,
                  edgecolors="white", linewidth=1.5)
    for i, yy in enumerate(y):
        for j, xx in enumerate(x):
            if np.isfinite(Z[i, j]):
                cell_text(ax, xx, yy, short(Z[i, j]), norm(Zc[i, j]) > 0.55)
    fail_cells(ax, x, y, fail)
    axes(ax, x, y, title, **kw)


def header(fig, title, sub, sub_y):
    fig.suptitle(title, fontsize=13, x=0.01, ha="left", y=0.995)
    fig.text(0.01, sub_y, sub, fontsize=9.5, color=MUTED, ha="left", va="top")


def predict(n):
    S = dict(np.load(os.path.join(HERE, f"surrogate_map_N{n}.npz")))
    n = int(S["N"])
    x, y = S["gamma"], S["xi_h"]
    fig, axs = plt.subplots(1, 2, figsize=(14, 6.4), gridspec_kw=dict(wspace=0.15))
    fig.subplots_adjust(top=0.8, bottom=0.18, left=0.06, right=0.99)
    bound_panel(axs[0], x, y, S["worst"], {})
    predictions(axs[0], x, n, None)
    error_panel(axs[1], x, y, S["E1"], "$E_1=\\|\\phi-\\phi_e\\|_1/\\|\\phi_e\\|_1$ at $t=1$", {}, ylabel=False)
    h, l = class_handles()
    fig.legend(h + [Line2D([], [], color=INK, ls=(0, (5, 3)), lw=1.4)],
               l + ["Mirjalili et al. (2020) bound, $\\Delta x=H/N$"], loc="lower center", frameon=False,
               fontsize=10, ncol=5, bbox_to_anchor=(0.5, 0.0))
    m, e = f"{float(S['dt']):.2e}".split("e")
    header(fig, f"1D prediction at $N={n}$: a flat interface carried once around a periodic domain",
           f"Neko's CDI step for $\\phi$ in 1D, $H=1/50$, exact normal, $\\Delta t={m}\\times10^{{{int(e)}}}$. "
           "No curvature or strain: it predicts boundedness, not shape error.", 0.93)
    print("wrote", style.save(fig, f"prediction_N{n}", os.path.join(HERE, "figs")))
    plt.close(fig)


def num(r, k):
    v = r.get(k, "")
    return float(v) if v not in ("", "nan", None) else np.nan


def sweep_case(rows, case, tag, note, out):
    n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
    x = np.array(sorted({float(r["gamma"]) for r in rows}))
    y = np.array(sorted({float(r["xi_h"]) for r in rows}))
    W, Er, Es, Ev, D = (np.full((len(y), len(x)), np.nan) for _ in range(5))
    fail = {}
    for r in rows:
        ij = (list(y).index(float(r["xi_h"])), list(x).index(float(r["gamma"])))
        w = num(r, "worst")
        if r.get("status", "ok") != "ok":
            t = num(r, "t_log")
            div = r["status"] == "diverged" or w > DIV_WORST            # inf > DIV_WORST; nan (no log) is not
            fail[ij] = ("div." if div else "stopped" if np.isfinite(t) else "no data", None if np.isnan(t) else t)
            continue
        W[ij], Er[ij], Es[ij], Ev[ij], D[ij] = w, num(r, "E_r"), num(r, "E_s"), abs(num(r, "E_v")), num(r, "d_mean")
    sp = os.path.join(HERE, f"surrogate_map_N{n}.npz")
    S = dict(np.load(sp)) if os.path.exists(sp) else None

    fig, axs = plt.subplots(2, 3, figsize=(17, 10.5), gridspec_kw=dict(wspace=0.22, hspace=0.32))
    fig.subplots_adjust(top=0.88, bottom=0.07, left=0.05, right=0.99)
    a = axs.ravel()
    bound_panel(a[0], x, y, W, fail, xlabel=False)
    predictions(a[0], x, n, S)
    for k, (Z, title) in enumerate([(Er, "$E_r$"), (Es, "$E_s$ (counts GLL nodes)"), (Ev, "$|E_v|$"),
                                    (D, "$d_{\\mathrm{mean}}/H$, mean distance of the $\\phi=0.5$ contour")], 1):
        error_panel(a[k], x, y, Z, title, fail, xlabel=k >= 3, ylabel=k == 3)
        unbounded_marks(a[k], x, y, W)
    h, l = class_handles()
    h += [Line2D([], [], color=INK, ls=(0, (5, 3)), lw=1.4), Patch(color=W_COLS[3]),
         Patch(facecolor=DIV_COL, edgecolor=DIV_EDGE, hatch="xx")]
    l += ["Mirjalili et al. (2020) bound, $\\Delta x=H/N$", "corner mark: unbounded, overshoot $>10^{-6}$",
          "diverged at $t$ (last log line)"]
    if S is not None:
        h.insert(5, Line2D([], [], color=INK, ls=":", lw=1.4))
        l.insert(5, "1D prediction: overshoot $=10^{-6}$")
    if any(k != "div." for k, _ in fail.values()):
        h.append(Patch(color=STOP_COL))
        l.append("stopped before $T$, not diverged; or no data")
    a[5].axis("off")
    a[5].legend(h, l, loc="upper left", frameon=False, fontsize=10.5, handlelength=2.6, borderaxespad=0)
    a[5].text(0, 0.12, "One Neko run per cell. Errors at the end time, against\nthe exact shape at that frame's time; "
              "overshoot is\nthe worst over the run.", transform=a[5].transAxes, fontsize=10, color=MUTED, va="top")
    header(fig, f"{CASE.get(case, case)}, $N={n}$, $H=1/50$", note or tag, 0.955)
    print("wrote", style.save(fig, f"{tag}_{case}_heatmaps", out))
    plt.close(fig)


def sweep(fn, tag, case=None, note=None):
    rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "")]
    cases = sorted({r["case"] for r in rows}) if case is None else [case]
    if not rows or not all(any(r["case"] == c for r in rows) for c in cases):
        sys.exit(f"{fn}: no rows for {cases}")
    for c in cases:
        sweep_case([r for r in rows if r["case"] == c], c, tag, note,
                   os.path.join(os.path.dirname(os.path.abspath(fn)), "figs"))


if __name__ == "__main__":
    args = sys.argv[1:]
    note = None
    if "--note" in args:
        k = args.index("--note")
        note = args[k + 1]
        del args[k:k + 2]
    if args and args[0] == "predict":
        predict(int(args[1]) if len(args) > 1 else 5)
    elif args and args[0] == "sweep" and len(args) >= 3:
        sweep(args[1], args[2], args[3] if len(args) > 3 else None, note)
    else:
        sys.exit(__doc__)
