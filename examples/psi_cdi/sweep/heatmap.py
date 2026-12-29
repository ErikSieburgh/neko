"""heatmap.py: the (xi, gamma/u_max) heatmaps of a Neko sweep, in post/style.py; xi = N eps/H.

usage: heatmap.py sweep <results.csv> <tag> [case] [--label TEXT] [--axis xi|eps]
                                                   -> <csv dir>/figs/<tag>_<case>_{bounded,shape,more}.*
       heatmap.py maps <out dir> <tag> <results.csv>...  -> <out dir>/<tag>_{<case>_N<n>,maps}_{overshoot,E_r,d_mean}.*
       heatmap.py edge <out dir> <tag> <results.csv>...  -> <out dir>/<tag>_<case>_edge.*
       heatmap.py fold <out dir> <tag> <results.csv>...  -> <out dir>/<tag>_fold.{png,pdf,svg,txt}
       heatmap.py shape <out dir> <tag> <results.csv>... -> <out dir>/<tag>_shape.{png,pdf,svg,txt}
       heatmap.py level <out dir> <tag> <results.csv>... -> <out dir>/<tag>_level.{png,pdf,svg,txt}
       heatmap.py collapse <out dir> <tag> <results.csv>... -> <out dir>/<tag>_collapse.{png,pdf,svg,txt}

maps: paper figures of the worst overshoot, E_r and d_mean/H: one file per case and N, and `maps`, all of them in one
      figure. Several csvs of one N are pooled. A cell is one simulation and reaches halfway to its neighbours in the
      same gamma column: extra xi in a column give thinner cells there. The overshoot has four colours, split at
      W_LIM; a line borders the cells at most BOUND, a cross marks a diverged one. The errors show only the cells at
      most BOUND, the rest is grey; one colour scale per case for all N. Zalesak's overshoot: above the dotted line,
      eps = EPS_EDGE, the domain edge can add to it (H from the manifest.csv next to the csv; no manifest, no line).
      No text explains this in the figure: say it in the caption.
--axis: the vertical axis, xi (default) or eps/H (the pilots' committed figures).
edge: one map per case of the three overshoot edges (EDGES) of every csv (one N each) on the shared (xi,
      gamma/u_max) plane: per gamma column, the xi from which every cell up has worst <= 1e-12, 1e-6 and 1e-3,
      log-log interpolated as in fold. A triangle on the grid's floor: the edge is at or below the lowest row. An
      edge the grid does not reach has no point; the note under the map lists it. For Zalesak the note says "not
      decided" when the top cells have phi's tail at the domain edge, exp(-ZAL_GAP/eps), above the level: their worst can
      come from the box (README, Three checks on egidius, 3). It then names the gammas where the widest cell
      with a tail below the level meets it. eps is read from the manifest.csv next to the csv.
fold: the fold test (README, § The fold test), one csv per N of `gen_sweep.py ladder` cells: worst against xi, one
      curve per N, a panel per gamma/u_max, the 1D surrogate's curve (surrogate_curve_N<N>.npz) dashed where it
      exists (the drop only). Per gamma and N, the edge xi* (worst <= 1e-6 from there up; log-log interpolated between the two rungs
      that bracket it) and the shift xi*(N)/xi*(5); also the least-squares log-xi shift of the whole curve onto
      N = 5's (worst clipped at FOLD_FLOOR, at least 3 points in N = 5's range). <tag>_fold.txt holds the numbers,
      and the edges at worst <= 1e-3 and 1e-12 (lines `edge3`, `edge12`; nan with no upper bracket: not reached).
shape: the same ladder csvs, shape error against xi, one curve per N, a column per gamma/u_max: E_s (a zero, no node
      between the two curves, is an open marker on the panel's floor) and d_mean/H; cells with worst > 1e-6 are
      faded. <tag>_shape.txt: for d_mean, d_mean/d_mean0 and E_r, per gamma and N, the least-squares log-xi shift
      onto N = 5's curve (as fold), its rms in log10, the rms at no shift, and the mean ratio to N = 5 at equal xi.
level: the same ladder csvs, E_r against xi, raw and over its value at xi = 1.2, one curve per N, a row per
      gamma/u_max; the band runs from the lowest 1e-3 to the highest 1e-6 edge of the N. <tag>_level.txt: per N, E_r, d_mean and E_s at xi = 1.0 to
      1.3 over their ladder minimum, worst at xi = 1.0 and 1.3 (log-log interpolated), and the spread of log10 E_r and
      log10 d_mean about a common curve once each N has its own height, on xi, eps/H and eps/h_GLL,min, over the
      axis range all the N share.
collapse: the 1e-6 edge against gamma/u_max, on eps/H (left) and on xi (right), one colour per N, with the 1e-12 edge
      as a thin pale line: the 1D surrogate's (surrogate_curve_N<N>.npz, lines) and the 1e-6 edges of the cases in 2D
      (the csvs of `gen_sweep.py edge` or `ladder`; a bar from the last rung above 1e-6 to the first from which every
      rung is below, a mark at the log-log interpolated edge; marks at one gamma are spread sideways to be seen).
      Several csvs of one N are pooled. On xi also the central-difference line (1 + u_max/gamma)/2, a sufficient
      condition, the 1e-6 edge measured at N = 1, where the 1D model is central differences, and the 1e-6 fit of
      surrogate_fit.txt. A column whose rungs do not bracket the edge has no bar; the note under the figure lists it.
      Also one PDF per panel for a paper, at printed size, with no title and eps/(H/N) for xi:
      <tag>_paper_eps_over_{H,dx}.pdf.
      <tag>_collapse.txt: per edge (edge6, edge12), case, gamma and N, the 1D and the 2D edge, the bracket, and the
      ratios to the 1D edge and the fit.

Every map of `sweep` prints its value in each cell; files are .png, .pdf and .svg.
Per case in the csv (or only [case]: zalesak | drop | rk), repeat cells (rep = 1) left out:
         bounded  the worst violation of [0, 1] in classes, with the line eps/dx = (1 + u_max/gamma)/2: above it
                  second-order central differences on a uniform mesh are bounded (proved with explicit Euler, tested
                  with RK2-RK4); a sufficient condition. It is drawn at
                  dx = H/N, the mean GLL spacing, as a reference only: it is not a bound for GLL with BDF3/EXT3.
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
from matplotlib.colors import LinearSegmentedColormap, LogNorm, BoundaryNorm, ListedColormap, Normalize
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from post import style  # noqa: E402

style.setup()
PALETTE = style.PALETTE
INK = PALETTE["text"]
CASE = {"zalesak": "Zalesak's disk", "drop": "translating drop", "rk": "Rider–Kothe vortex"}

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
EPS_EDGE = 0.007                        # Zalesak: above this eps phi's tail at the domain edge, 0.1 away, passes 1e-6
W_LIM = (-12, -6, -3)                   # maps: log10 of the overshoot classes' limits; blue at most BOUND, red above
W_MAP = ListedColormap([style.KTH[k] for k in ("kth_blue", "sky_blue", "light_brick", "brick")])
ERR_MAP = LinearSegmentedColormap.from_list("error", [style.KTH[k] for k in ("light_brick", "brick", "dark_brick")])
CDL = dict(color=INK, ls=(0, (5, 3)), lw=1.4)
N1_COL = "#8A8A8A"
PAPER_SIZE = (3.4, 2.8)                 # inches at printed size: include the PDF unscaled
PAPER_RC = {"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9, "axes.labelsize": 9.5,
            "xtick.labelsize": 8, "ytick.labelsize": 8, "legend.fontsize": 7.5, "axes.linewidth": 0.6,
            "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
            "figure.constrained_layout.use": True, "pdf.fonttype": 42}
MAPS = {"worst": ("overshoot", "overshoot"), "E_r": ("E_r", "$E_r$"), "d_mean": ("d_mean", "$d_{\\mathrm{mean}}/H$")}
AXIS = {"xi": ("xi", "$\\xi=N\\varepsilon/H$"), "eps": ("xi_h", "$\\varepsilon/H$")}


def edges(v):
    lv = np.log(v)
    d = np.diff(lv)
    return np.exp(np.concatenate(([lv[0] - d[0] / 2], (lv[:-1] + lv[1:]) / 2, [lv[-1] + d[-1] / 2])))


def short(v):
    if v <= 1e-12:
        return "0"
    m, e = f"{v:.1e}".split("e")
    return f"{m}e{int(e)}"


def axes(ax, x, y, title, ylabel="$\\xi=N\\varepsilon/H$"):
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(x, [f"{v:.3g}" for v in x])
    ax.set_yticks(y, [f"{v:.3g}" for v in y])
    ax.minorticks_off()
    ax.set_xlim(edges(x)[0], edges(x)[-1])
    ax.set_ylim(edges(y)[0], edges(y)[-1])
    ax.set_xlabel("$\\gamma/u_{\\max}$")
    if ylabel:
        ax.set_ylabel(ylabel)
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


def num(r, k):
    v = r.get(k, "")
    return float(v) if v not in ("", "nan", None) else np.nan


def failed(r):
    """"" for a finished cell, else "div.", "stopped" or "no data"."""
    if r.get("status", "ok") == "ok":
        return ""
    if r["status"] == "diverged" or num(r, "worst") > DIV_WORST:        # inf > DIV_WORST; nan (no log) is not
        return "div."
    return "stopped" if np.isfinite(num(r, "t_log")) else "no data"


def sweep_case(rows, case, tag, label, out, axis="xi"):
    n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
    key, ylab = AXIS[axis]
    x = np.array(sorted({float(r["gamma"]) for r in rows}))
    y = np.array(sorted({float(r[key]) for r in rows}))
    W, Er, Es, Ev, D = (np.full((len(y), len(x)), np.nan) for _ in range(5))
    fail = {}
    for r in rows:
        ij = (list(y).index(float(r[key])), list(x).index(float(r["gamma"])))
        if failed(r):
            fail[ij] = failed(r)
            continue
        W[ij], Er[ij], Es[ij], Ev[ij], D[ij] = num(r, "worst"), num(r, "E_r"), num(r, "E_s"), abs(num(r, "E_v")), num(r, "d_mean")
    head = f"{CASE.get(case, case)}, $N={n}$" + (f" ({label})" if label else "")
    stem = f"{tag}_{case}"
    unb = [Patch(color=W_COLS[3])], ["overshoot $>10^{-6}$"]

    fig, ax = plt.subplots(figsize=(8.6, 6.6))
    bound_map(fig, ax, x, y, W, fail)
    g = np.geomspace(edges(x)[0], edges(x)[-1], 200)
    ax.plot(g, (1 / g + 1) / (2 * (n if axis == "eps" else 1)), **CDL)
    h, l = [Line2D([], [], **CDL)], ["$(1+u_{\\max}/\\gamma)/2$: central differences at $\\Delta x=H/N$"]
    axes(ax, x, y, f"{head}: worst overshoot", ylab)
    ax.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, -0.12), frameon=False, fontsize=10)
    fig.tight_layout()
    save(fig, f"{stem}_bounded", out)

    fig, ax = plt.subplots(figsize=(7.6, 6.6))
    error_map(ax, x, y, Es, fail)
    unbounded_marks(ax, x, y, W)
    axes(ax, x, y, f"{head}: shape error $E_s$", ylab)
    ax.legend(*unb, loc="upper center", bbox_to_anchor=(0.5, -0.12), frameon=False, fontsize=10)
    fig.tight_layout()
    save(fig, f"{stem}_shape", out)

    fig, axs = plt.subplots(1, 3, figsize=(18, 6.4), gridspec_kw=dict(wspace=0.18))
    fin = Ev[np.isfinite(Ev)]
    for k, (Z, t) in enumerate([(Er, "$E_r$"), (Ev, "$|E_v|$"), (D, "$d_{\\mathrm{mean}}/H$")]):
        error_map(axs[k], x, y, Z, fail, neutral=k == 1 and fin.size and fin.max() < EV_ROUNDOFF)
        unbounded_marks(axs[k], x, y, W)
        axes(axs[k], x, y, t, ylabel=ylab if k == 0 else None)
    fig.suptitle(head, fontsize=14, x=0.01, y=0.97, ha="left")
    fig.legend(*unb, loc="lower center", frameon=False, fontsize=10)
    fig.subplots_adjust(top=0.85, bottom=0.2, left=0.05, right=0.99)
    save(fig, f"{stem}_more", out)


def sweep(fn, tag, case=None, label=None, axis="xi"):
    rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "")]
    cases = sorted({r["case"] for r in rows}) if case is None else [case]
    if not rows or not all(any(r["case"] == c for r in rows) for c in cases):
        sys.exit(f"{fn}: no rows for {cases}")
    for c in cases:
        sweep_case([r for r in rows if r["case"] == c], c, tag, label,
                   os.path.join(os.path.dirname(os.path.abspath(fn)), "figs"), axis)


FOLD_FLOOR = 1e-13                      # fold: worst below this is round-off (and 0 prints as 0)


BOUND3, BOUND12 = 1e-3, 1e-12           # the loosest edge, and the round-off class of W_EDGES
EDGES = ((BOUND12, "10^{-12}", dict(ls="-", marker="o")), (BOUND, "10^{-6}", dict(ls=(0, (5, 2)), marker="s")),
         (BOUND3, "10^{-3}", dict(ls=(0, (1, 1.5)), marker="o", mfc="white")))
ZAL_GAP = 0.1                           # Zalesak: the disk's closest distance to the edge of the unit square
SCORED = ("ok", "partial")              # statuses whose worst counts (partial: measure_sweep.py)


def fold_edge(x, w, bound=BOUND):
    """The xi from which worst <= bound: (value, lo, hi). lo, hi bracket it; nan where the rungs do not."""
    bad = np.where(~(w <= bound))[0]
    if not bad.size:
        return np.nan, np.nan, x[0]                   # bounded at every rung: at or below x[0]
    i = bad[-1]
    if i == len(x) - 1:
        return np.nan, x[-1], np.nan                  # unbounded at the top rung
    la, lb = np.log10(np.clip(w[i:i + 2], FOLD_FLOOR, 1.0))       # a diverged rung (inf) counts as 1
    f = (la - np.log10(bound)) / (la - lb) if la > lb else 0.5
    return float(np.exp(np.log(x[i]) + f * (np.log(x[i + 1]) - np.log(x[i])))), x[i], x[i + 1]


def ladder(rows, g):
    """(xi, worst) of one gamma column, xi ascending; inf where the cell did not finish."""
    col = sorted((float(r["xi"]), num(r, "worst") if r.get("status", "ok") in SCORED else np.inf)
                 for r in rows if float(r["gamma"]) == g)
    return np.array([c[0] for c in col]), np.array([c[1] for c in col])


def tail_xi(fn, case, bound):
    """The xi up to which Zalesak's tail at the domain edge, exp(-ZAL_GAP/eps), is at most bound; inf for other cases."""
    mf = os.path.join(os.path.dirname(os.path.abspath(fn)), "manifest.csv")
    if case != "zalesak" or not os.path.exists(mf):
        return np.inf
    m = next(csv.DictReader(open(mf)))
    return ZAL_GAP / np.log(1 / bound) * float(m["xi"]) / float(m["eps"])


def edge(out, tag, fns):
    sets = []
    for fn in fns:
        rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "")]
        sets.append((int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"]))), rows, fn))
    sets.sort(key=lambda t: t[0])
    for case in sorted({r["case"] for _, rows, _ in sets for r in rows}):
        allr = [r for _, rows, _ in sets for r in rows if r["case"] == case]
        x = np.array(sorted({float(r["gamma"]) for r in allr}))
        y = np.array(sorted({float(r["xi"]) for r in allr}))
        ex, ey = edges(x), edges(y)
        fig, ax = plt.subplots(figsize=(8.0, 6.4))
        miss = {}                       # (note, edge, gammas) -> the N it holds for
        for k, (n, rows, fn) in enumerate(sets):
            rows = [r for r in rows if r["case"] == case]
            gs, col = [g for g in x if any(float(r["gamma"]) == g for r in rows)], PALETTE[f"phase{k + 1}"]
            for bound, name, sty in EDGES:
                e = [fold_edge(*ladder(rows, g), bound) for g in gs]
                ax.plot(gs, [v[0] for v in e], color=col, lw=2.0, ms=6, mew=1.6, **sty)
                low = [g for g, v in zip(gs, e) if np.isnan(v[0]) and np.isfinite(v[2])]
                ax.plot(low, [y[0]] * len(low), "v", color=col, ms=8, mew=1.6, mfc=sty.get("mfc", col))
                off = [g for g, v in zip(gs, e) if np.isnan(v[0]) and not np.isfinite(v[2])]
                top = tail_xi(fn, case, bound)
                lad = {g: ladder(rows, g) for g in off}
                und = [g for g in off if lad[g][0][-1] > top]           # the top cells cannot decide it
                met = [g for g in und if (lad[g][0] <= top).any() and lad[g][1][lad[g][0] <= top][-1] <= bound]
                for what, gg in (("Not reached on this grid", [g for g in off if g not in und]),
                                 ("Not decided, the wide cells feel the domain edge", und),
                                 ("Met by the widest cell that does not", met)):
                    if gg:
                        where = "every $\\gamma$" if len(gg) == len(gs) else \
                            "$\\gamma/u_{\\max}$ " + ", ".join(f"{g:.3g}" for g in gg)
                        miss.setdefault((what, name, where), []).append(str(n))
        g = np.geomspace(ex[0], ex[-1], 200)
        ax.plot(g, (1 / g + 1) / 2, **CDL)
        axes(ax, x, y, f"{CASE.get(case, case)}: worst overshoot at most the label above each line")
        ax.set_xlim(ex[0], ex[-1])
        ax.set_ylim(ey[0], ey[-1])
        ax.grid(True, color=PALETTE["guide"], lw=0.6)
        h = [Line2D([], [], color=PALETTE[f"phase{k + 1}"], lw=2.2, label=f"$N={n}$") for k, (n, *_) in enumerate(sets)]
        h += [Line2D([], [], color=INK, lw=1.6, ms=6, label=f"${name}$", **sty) for _, name, sty in EDGES]
        h += [Line2D([], [], label="$(1+u_{\\max}/\\gamma)/2$, central differences", **CDL)]
        ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.12), frameon=False, fontsize=10, ncol=len(h),
                  columnspacing=1.0, handletextpad=0.4)
        note = [f"{what}: ${name}$ at $N$ = {', '.join(ns)} ({where})" for (what, name, where), ns in sorted(miss.items(), key=lambda t: t[0][0], reverse=True)]
        fig.text(0.02, 0.01, "\n".join(note), fontsize=9.5, va="bottom")
        fig.tight_layout(rect=(0, 0.035 * len(note), 1, 1))
        save(fig, f"{tag}_{case}_edge", out)


def map_cells(rows):
    """One case and N: log2 gamma, the cell borders, log10 of worst (diverged: 1), E_r and d_mean, and the diverged cells.

    Each gamma column has its own xi. The rows are the borders of all columns together, so a cell can span several."""
    g = sorted({float(r["gamma"]) for r in rows})
    col = [sorted((r for r in rows if float(r["gamma"]) == v), key=lambda r: float(r["xi"])) for v in g]
    b = [np.round(np.log2(edges(np.array([float(r["xi"]) for r in c]))), 9) for c in col]
    ex = np.unique(np.concatenate(b))
    m = {k: np.full((len(ex) - 1, len(g)), np.nan) for k in ("worst", "E_r", "d_mean")}
    div = []
    for j, c in enumerate(col):
        for r, lo, hi in zip(c, b[j][:-1], b[j][1:]):
            why, ij = failed(r), (slice(*np.searchsorted(ex, (lo, hi))), j)
            if why == "div.":
                div.append((np.log2(g[j]), np.log2(float(r["xi"]))))
            for k in m:
                v = num(r, k) if not why else 1.0 if why == "div." and k == "worst" else np.nan
                m[k][ij] = np.log10(np.clip(v, FOLD_FLOOR, 1.0) if k == "worst" else v) if v > 0 or k == "worst" else np.nan
    return dict(lg=np.log2(g), eg=np.log2(edges(np.array(g))), ex=ex, div=np.array(div).reshape(-1, 2), **m)


def map_panel(ax, p, key, norm, eps_edge, glim, xlim):
    """One map. eps_edge: log2 xi of the dotted line, or None."""
    ok, eg, ex = p["worst"] <= np.log10(BOUND), p["eg"], p["ex"]
    ax.set_facecolor(style.KTH["light_grey"])
    if key == "worst":
        z = np.ma.masked_where(np.isnan(p[key]), np.digitize(p[key], W_LIM, right=True))
        im = ax.pcolormesh(eg, ex, z, cmap=W_MAP, vmin=-0.5, vmax=3.5, edgecolors="face", linewidth=0.1)
        seg = [[(eg[j], ex[i + 1]), (eg[j + 1], ex[i + 1])] for i, j in zip(*np.where(ok[1:] != ok[:-1]))]
        seg += [[(eg[j + 1], ex[i]), (eg[j + 1], ex[i + 1])] for i, j in zip(*np.where(ok[:, 1:] != ok[:, :-1]))]
        ax.add_collection(LineCollection(seg, colors=INK, linewidths=0.9, capstyle="projecting"))
        ax.plot(*p["div"].T, "x", color="white", ms=3.6, mew=0.8)
        if eps_edge is not None and xlim[0] < eps_edge < xlim[1]:
            ax.axhline(eps_edge, color=INK, lw=0.7, ls=(0, (1, 2)))
    else:
        im = ax.pcolormesh(eg, ex, np.ma.masked_where(~ok, p[key]), cmap=ERR_MAP, norm=norm, edgecolors="face", linewidth=0.1)
    ax.set_xlim(*glim)
    ax.set_ylim(*xlim)
    ax.set_xticks(p["lg"], [f"{2 ** v:.3g}" if v >= 0 else f"1/{2 ** -v:.3g}" for v in p["lg"]])
    yt = [t for t in (0.3, 0.5, 0.7, 1, 1.5, 2, 3, 4, 6) if xlim[0] <= np.log2(t) <= xlim[1]]
    ax.set_yticks(np.log2(yt), [f"{t:g}" for t in yt])
    ax.spines[:].set_visible(True)
    return im


def map_bar(fig, im, key, **where):
    cb = fig.colorbar(im, **where)
    t, lab = ([0.5, 1.5, 2.5], [f"$10^{{{v}}}$" for v in W_LIM]) if key == "worst" else log_ticks(im.norm.vmin, im.norm.vmax)
    cb.set_ticks(t, labels=lab)
    cb.ax.minorticks_off()
    cb.outline.set_visible(False)
    cb.set_label(MAPS[key][1])


def log_ticks(lo, hi):
    """Ticks (log10) and labels: the decades in [lo, hi], or 1, 2 and 5 times them when fewer than three fit."""
    dec = range(int(np.floor(lo)), int(np.ceil(hi)) + 1)
    for ms in ((1,), (1, 2, 5)):
        t = [(m, k) for k in dec for m in ms if lo <= np.log10(m) + k <= hi]
        if len(t) >= 3:
            break
    return [np.log10(m) + k for m, k in t], [(f"${m}\\times" if m > 1 else "$") + f"10^{{{k}}}$" for m, k in t]


def maps(out, tag, fns):
    pool, H = {}, {}
    for fn in fns:
        rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "")]
        n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
        man = os.path.join(os.path.dirname(os.path.abspath(fn)), "manifest.csv")
        if os.path.exists(man):
            m = next(csv.DictReader(open(man)))
            h = float(m["eps"]) / float(m["xi_h"])
            if not np.isclose(H.setdefault(n, h), h):
                sys.exit(f"{fn}: another H than the csv before it at N = {n}")
        for r in rows:
            c = pool.setdefault((r["case"], n), {})
            if c.setdefault((r["xi"], r["gamma"]), r) is not r:
                sys.exit(f"{fn}: {r['tag']} at N = {n} is there twice")
    cells = {k: map_cells(list(c.values())) for k, c in pool.items()}
    cases, ns = sorted({c for c, _ in cells}), sorted({n for _, n in cells})
    edge = {k: np.log2(EPS_EDGE * k[1] / H[k[1]]) if k[0] == "zalesak" and k[1] in H else None for k in cells}
    lim = [(min(p[k][0] for p in cells.values()), max(p[k][-1] for p in cells.values())) for k in ("eg", "ex")]
    xl, yl = "$\\gamma/u_{\\max}$", "$\\xi=N\\varepsilon/H$"

    def write(fig, name):                                       # the size as drawn: the figures line up side by side
        os.makedirs(out, exist_ok=True)
        for ext in ("png", "pdf", "svg"):
            fig.savefig(os.path.join(out, f"{tag}_{name}.{ext}"), dpi=300)
        plt.close(fig)
        print("wrote", os.path.join(out, f"{tag}_{name}.png"))

    with plt.rc_context({**PAPER_RC, "savefig.bbox": None, "figure.constrained_layout.use": False}):
        for key, (file, _) in MAPS.items():
            norm = {}
            for c in cases:                                                 # the errors of the bounded cells of every N
                v = np.concatenate([p[key][p["worst"] <= np.log10(BOUND)] for (d, _), p in cells.items() if d == c])
                norm[c] = Normalize(np.nanmin(v), np.nanmax(v)) if v.size else Normalize(-1, 0)
            for (c, n), p in cells.items():
                fig = plt.figure(figsize=(3.4, 2.6))
                ax = fig.add_axes([0.145, 0.165, 0.6, 0.8])
                im = map_panel(ax, p, key, norm[c], edge[c, n], p["eg"][[0, -1]], p["ex"][[0, -1]])
                ax.set(xlabel=xl, ylabel=yl)
                map_bar(fig, im, key, cax=fig.add_axes([0.77, 0.165, 0.03, 0.8]))
                write(fig, f"{c}_N{n}_{file}")
            fig, axs = plt.subplots(len(cases), len(ns), figsize=(0.9 + 2.0 * len(ns), 0.5 + 1.8 * len(cases)), sharex=True,
                                    sharey=True, squeeze=False, layout="constrained")
            for i, c in enumerate(cases):
                for j, n in enumerate(ns):
                    if (c, n) not in cells:
                        axs[i, j].set_visible(False)
                        continue
                    im = map_panel(axs[i, j], cells[c, n], key, norm[c], edge[c, n], *lim)
                    if len(cells[c, n]["lg"]) > 4:                          # every second label fits
                        axs[i, j].set_xticks(axs[i, j].get_xticks()[::2], [t.get_text() for t in axs[i, j].get_xticklabels()[::2]])
                    if i == 0:
                        axs[i, j].set_title(f"$N={n}$", fontsize=9.5)
                axs[i, 0].set_ylabel(f"{c.capitalize()}\n$\\xi$")
                if key != "worst":
                    map_bar(fig, im, key, ax=axs[i], pad=0.015, aspect=16)
            if key == "worst":
                map_bar(fig, im, key, ax=axs, pad=0.015, aspect=32)
            fig.supxlabel(xl, fontsize=9.5)
            write(fig, f"maps_{file}")


def fold_lsq(x5, w5, x, w):
    """The log-xi shift s that puts (x / s, w) on N = 5's curve, least squares in log10 worst; nan if < 3 points."""
    l5, v5 = np.log(x5), np.log10(np.maximum(w5, FOLD_FLOOR))
    v = np.log10(np.maximum(w, FOLD_FLOOR))
    best, arg = np.inf, np.nan
    for ls in np.linspace(np.log(0.3), np.log(3.0), 4001):
        lx = np.log(x) - ls
        m = (lx >= l5[0]) & (lx <= l5[-1])
        if m.sum() < 3:
            continue
        r = np.mean((v[m] - np.interp(lx[m], l5, v5)) ** 2)
        if r < best:
            best, arg = r, float(np.exp(ls))
    return arg, best


def fold(out, tag, fns):
    from numpy.polynomial import legendre as L

    def hmin(n):
        return (1 + np.sort(L.Legendre.basis(n).deriv().roots().real)[0]) / 2

    data = {}
    for fn in fns:
        rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "")]
        case = rows[0]["case"]                        # one case per ladder csv
        rows = [r for r in rows if r["case"] == case]
        n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
        for g in sorted({float(r["gamma"]) for r in rows}):
            data[(g, n)] = ladder(rows, g)
    gams = sorted({g for g, _ in data})
    ns = sorted({n for _, n in data})
    hyp = {"xi": lambda n: 1.0, "eps/H": lambda n: n / 5, "eps/hmin": lambda n: n * hmin(n) / (5 * hmin(5))}
    lines = [f"# heatmap.py fold: {' '.join(fns)}", "# per gamma/u_max and N: xi* (bracket lo hi), shift = xi*(N)/xi*(5), "
             "lsq = the least-squares shift of the curve (rms in log10 worst after it)"]
    fig, axs = plt.subplots(1, len(gams), figsize=(6.4 * len(gams), 5.6), sharey=True)
    axs = np.atleast_1d(axs)
    for a, g in zip(axs, gams):
        x5, w5 = data[(g, 5)]
        e5 = fold_edge(x5, w5)[0]
        for k, n in enumerate(ns):
            x, w = data[(g, n)]
            col = PALETTE[f"phase{k + 1}"]
            wp = np.where(np.isfinite(w), np.maximum(w, FOLD_FLOOR), np.nan)
            a.plot(x, wp, "o-", color=col, lw=2.0, ms=6, label=f"$N={n}$")
            div = ~np.isfinite(w)
            if div.any():
                a.plot(x[div], np.full(div.sum(), 0.3), "x", color=col, ms=9, mew=2.2)
            sf = os.path.join(HERE, f"surrogate_curve_N{n}.npz")
            if case == "drop" and os.path.exists(sf):          # the surrogate is the 1D translated slab
                S = np.load(sf)
                j = list(np.round(S["gamma"], 5)).index(round(g, 5))
                a.plot(S["xi"], np.maximum(S["worst"][:, j], FOLD_FLOOR), ls=(0, (4, 3)), color=col, lw=1.1, alpha=0.8)
            e, lo, hi = fold_edge(x, w)
            sh = e / e5 if n != 5 else 1.0
            ls, rms = fold_lsq(x5, w5, x, w) if n != 5 else (1.0, 0.0)
            lines.append(f"gamma {g:6.4f} N {n} xi* {e:7.4f} bracket {lo:7.4f} {hi:7.4f} shift {sh:6.3f} "
                         f"lsq {ls:6.3f} rms {np.sqrt(rms):6.3f}")
            if np.isfinite(e):
                a.plot([e], [BOUND], "D", color=col, ms=7, mec="white", mew=1.0, zorder=4)
        a.axhline(BOUND, color=INK, lw=0.9, ls=(0, (1, 2)))
        a.set_xscale("log")
        a.set_yscale("log")
        xa = np.concatenate([data[(g, n)][0] for n in ns])
        a.set_xlim(xa.min() / 1.08, xa.max() * 1.08)
        tk = [t for t in (0.4, 0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5, 3.0) if xa.min() / 1.08 <= t <= xa.max() * 1.08]
        a.set_xticks(tk, [f"{t:g}" for t in tk])
        a.minorticks_off()
        a.set_ylim(FOLD_FLOOR / 3, 1.0)
        a.set_xlabel("$\\xi=N\\varepsilon/H$")
        a.set_title(f"$\\gamma/u_{{\\max}}={'1/8' if g == 0.125 else f'{g:g}'}$", fontsize=13, loc="left")
        a.grid(True, color=PALETTE["guide"], lw=0.6)
    axs[0].set_ylabel("worst overshoot of $\\phi$ outside $[0,1]$")
    h, l = axs[0].get_legend_handles_labels()
    h += ([Line2D([], [], color=INK, ls=(0, (4, 3)), lw=1.1)] if case == "drop" else []) + \
        [Line2D([], [], marker="D", ls="", color=INK, ms=7)]
    l += (["1D surrogate"] if case == "drop" else []) + ["edge $\\xi^*$ (worst $=10^{-6}$)"]
    fig.legend(h, l, loc="lower center", ncol=len(h), frameon=False, fontsize=10)
    fig.suptitle(f"{CASE[case]}: the bounded edge against $\\xi$ (zeros drawn at $10^{{-13}}$)", fontsize=14,
                 x=0.01, y=0.98, ha="left")
    fig.subplots_adjust(top=0.86, bottom=0.2, left=0.08, right=0.99, wspace=0.06)
    for (g, n), (k, b) in [(d, t) for t in (("edge3", BOUND3), ("edge12", BOUND12)) for d in sorted(data)]:
        e, lo, hi = fold_edge(*data[(g, n)], b)
        lines.append(f"{k} gamma {g:6.4f} N {n} xi {e:7.4f} bracket {lo:7.4f} {hi:7.4f}")
    for name, f in hyp.items():
        r = {n: f(n) for n in ns}
        lines.append(f"hypothesis {name} " + " ".join(f"r({n}) {r[n]:.4f}" for n in ns))
    open(os.path.join(out, f"{tag}_fold.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    save(fig, f"{tag}_fold", out)


def shape(out, tag, fns):
    data = {}
    for fn in fns:
        rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "") and r.get("status") == "ok"]
        case = rows[0]["case"]
        n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
        for r in rows:
            data.setdefault((float(r["gamma"]), n), []).append(
                (float(r["xi"]), num(r, "worst"), num(r, "E_s"), num(r, "d_mean"),
                 num(r, "d_mean") / num(r, "d_mean0"), num(r, "E_r")))
    data = {k: np.array(sorted(v)) for k, v in data.items()}
    gams = sorted({g for g, _ in data})
    ns = sorted({n for _, n in data})
    lines = [f"# heatmap.py shape: {' '.join(fns)}",
             "# per measure, gamma/u_max and N: lsq = the log-xi shift onto N = 5's curve, rms log10 after it, rms0 at",
             "# no shift, ratio = the geometric-mean ratio to N = 5 at equal xi"]
    for i, m in ((3, "d_mean"), (4, "d/d0"), (5, "E_r")):
        for g in gams:
            c5 = data[(g, 5)]
            l5 = np.log(c5[:, 0])
            for n in ns:
                if n == 5:
                    continue
                c = data[(g, n)]
                ls, ms = fold_lsq(c5[:, 0], c5[:, i], c[:, 0], c[:, i])
                k = (np.log(c[:, 0]) >= l5[0]) & (np.log(c[:, 0]) <= l5[-1])
                d = np.log10(c[k, i]) - np.interp(np.log(c[k, 0]), l5, np.log10(c5[:, i]))
                lines.append(f"{m} gamma {g:6.4f} N {n} lsq {ls:6.3f} rms {np.sqrt(ms):7.4f} "
                             f"rms0 {np.sqrt(np.mean(d ** 2)):7.4f} ratio {10 ** d.mean():7.3f}")

    es = np.concatenate([c[:, 2] for c in data.values()])
    zero = 10 ** (np.floor(np.log10(es[es > 0].min())) - 1)
    fig, axs = plt.subplots(2, len(gams), figsize=(6.0 * len(gams) + 0.6, 7.4), squeeze=False, sharex="col", sharey="row")
    for j, g in enumerate(gams):
        for i, (m, lab) in ((2, ("E_s", "shape error $E_s$")), (3, ("d_mean", "$d_{\\mathrm{mean}}/H$"))):
            a = axs[i - 2, j]
            for k, n in enumerate(ns):
                c, col = data[(g, n)], PALETTE[f"phase{k + 1}"]
                y = np.where(c[:, i] > 0, c[:, i], zero)
                a.plot(c[:, 0], y, "-", color=col, lw=2.0, alpha=0.45, zorder=2)
                for x, v, w, raw in zip(c[:, 0], y, c[:, 1], c[:, i]):
                    a.plot(x, v, "o", ms=7, mec=col, mfc=col if raw > 0 else "white", mew=1.6,
                           alpha=1.0 if w <= 1e-6 else 0.35, zorder=3)
            a.set_xscale("log")
            a.set_yscale("log")
            a.grid(True, color=PALETTE["guide"], lw=0.6)
            if i == 2 and (es == 0).any():
                a.set_ylim(bottom=zero / 2)
                t = [v for v in 10.0 ** np.arange(np.log10(zero) + 1, 0) if v < 3 * es.max()]
                a.set_yticks([zero] + t, ["0"] + [f"$10^{{{int(round(np.log10(v)))}}}$" for v in t])
            if j == 0:
                a.set_ylabel(lab)
            if i == 2:
                a.set_title(f"$\\gamma/u_{{\\max}}={'1/8' if g == 0.125 else f'{g:g}'}$", fontsize=13, loc="left")
            else:
                a.set_xlabel("$\\xi=N\\varepsilon/H$")
                xa = np.concatenate([data[(g, n)][:, 0] for n in ns])
                tk = [t for t in (0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5) if xa.min() / 1.08 <= t <= xa.max() * 1.08]
                a.set_xticks(tk, [f"{t:g}" for t in tk])
                a.minorticks_off()
    dot = lambda c, **k: Line2D([], [], marker="o", ls="", ms=7, mew=1.6, mec=c, mfc=k.pop("mfc", c), **k)
    h = [dot(PALETTE[f"phase{k + 1}"], label=f"$N={n}$") for k, n in enumerate(ns)]
    h.append(dot(INK, alpha=0.35, label="worst $>10^{-6}$"))
    if (es == 0).any():
        h.append(dot(INK, mfc="white", label="$E_s=0$"))
    fig.legend(handles=h, loc="lower center", ncol=len(h), columnspacing=1.2, handletextpad=0.3, frameon=False, fontsize=10)
    fig.suptitle(f"{CASE[case]}: shape error against $\\xi$", fontsize=14, x=0.01, y=0.985, ha="left")
    fig.subplots_adjust(top=0.9, bottom=0.15, left=0.16 if len(gams) == 1 else 0.09, right=0.98, hspace=0.1, wspace=0.06)
    open(os.path.join(out, f"{tag}_shape.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    save(fig, f"{tag}_shape", out)


def level(out, tag, fns):
    from numpy.polynomial import legendre as L

    data = {}
    for fn in fns:
        rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "") and r.get("status") == "ok"]
        case = rows[0]["case"]
        n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
        for r in rows:
            data.setdefault((float(r["gamma"]), n), []).append([float(r["xi"])] + [num(r, k) for k in
                                                                                   ("E_r", "d_mean", "E_s", "worst")])
    data = {k: np.array(sorted(v)) for k, v in data.items()}
    gams, ns = sorted({g for g, _ in data}), sorted({n for _, n in data})
    at = lambda c, i, xi, floor=0.0: float(np.exp(np.interp(np.log(xi), np.log(c[:, 0]), np.log(np.maximum(c[:, i], floor)))))
    lines = [f"# heatmap.py level: {' '.join(fns)}", "# over_min: value at xi 1.0 1.1 1.2 1.3 over the ladder's smallest, "
             "and the xi of that; E_s only where no rung is 0", "# spread: rms and max, decades, after one height per N; "
             "width: the axis range the N share"]
    for g in gams:
        for i, m in ((1, "E_r"), (2, "d_mean"), (3, "E_s")):
            for n in ns:
                c = data[(g, n)]
                if (c[:, i] > 0).all():
                    lines.append(f"over_min {m} gamma {g:6.4f} N {n} " + " ".join(
                        f"{at(c, i, x) / c[:, i].min():7.3f}" for x in (1.0, 1.1, 1.2, 1.3)) + f" {c[c[:, i].argmin(), 0]:7.4f}")
        for n in ns:
            lines.append(f"worst gamma {g:6.4f} N {n} " + " ".join(f"{at(data[(g, n)], 4, x, FOLD_FLOOR):.2e}" for x in (1.0, 1.3)))
        for i, m in ((1, "E_r"), (2, "d_mean")):
            for sel in ([n for n in ns if n >= 5], ns):
                for a, f in (("xi", lambda n: 1.0), ("eps/H", lambda n: 1 / n), ("eps/hmin", lambda n: 2 / n / (
                        1 + np.sort(L.Legendre.basis(n).deriv().roots().real)[0]))):
                    X = {n: np.log(data[(g, n)][:, 0] * f(n)) for n in sel}
                    lo, hi = max(v[0] for v in X.values()), min(v[-1] for v in X.values())
                    if hi - lo < 0.15:
                        continue
                    q = np.linspace(lo, hi, 60)
                    Y = np.array([np.interp(q, X[n], np.log10(data[(g, n)][:, i])) for n in sel])
                    Y -= Y.mean(1)[:, None]
                    Y -= Y.mean(0)
                    lines.append(f"spread {m} gamma {g:6.4f} N {','.join(map(str, sel))} on {a}: rms "
                                 f"{np.sqrt((Y ** 2).mean()):.3f} max {abs(Y).max():.3f} width {np.exp(hi - lo):.2f}")
    fig, axs = plt.subplots(len(gams), 2, figsize=(12.6, 4.4 * len(gams) + 1.0), squeeze=False)
    for j, g in enumerate(gams):
        for k, n in enumerate(ns):
            c, col = data[(g, n)], PALETTE[f"phase{k + 1}"]
            axs[j, 0].plot(c[:, 0], c[:, 1], "o-", color=col, lw=2.0, ms=6, label=f"$N={n}$")
            axs[j, 1].plot(c[:, 0], c[:, 1] / at(c, 1, 1.2), "o-", color=col, lw=2.0, ms=6)
        rel = np.concatenate([data[(g, n)][:, 1] / at(data[(g, n)], 1, 1.2) for n in ns])
        xa = np.concatenate([data[(g, n)][:, 0] for n in ns])
        e3, e6 = ([fold_edge(data[(g, n)][:, 0], data[(g, n)][:, 4], b) for n in ns] for b in (BOUND3, BOUND))
        band = min(v[0] if np.isfinite(v[0]) else v[2] for v in e3), max(v[0] for v in e6)
        for a, lab in zip(axs[j], ("$E_r$", "$E_r\\,/\\,E_r(\\xi=1.2)$")):
            a.axvspan(*band, color=PALETTE["guide"], alpha=0.6, lw=0, zorder=0)
            a.set_xscale("log")
            if a is axs[j, 0] or rel.max() > 5:
                a.set_yscale("log")
            else:
                a.set_ylim(0, 1.15 * rel.max())
            tk = [t for t in (0.5, 0.6, 0.7, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5) if xa.min() / 1.08 <= t <= xa.max() * 1.08]
            a.set_xticks(tk, [f"{t:g}" for t in tk])
            a.minorticks_off()
            a.set_ylabel(lab)
            if j == len(gams) - 1:
                a.set_xlabel("$\\xi=N\\varepsilon/H$")
        axs[j, 0].set_title(f"$\\gamma/u_{{\\max}}={'1/8' if g == 0.125 else f'{g:g}'}$", fontsize=13, loc="left")
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h + [Patch(color=PALETTE["guide"], alpha=0.6)], l + ["from the $10^{-3}$ to the $10^{-6}$ overshoot edge"],
               loc="lower center", ncol=len(h) + 1, frameon=False, fontsize=10)
    fig.suptitle(f"{CASE[case]}: error against $\\xi$, raw and relative", fontsize=14, x=0.01, y=0.985, ha="left")
    fig.tight_layout(rect=(0, 0.05, 1, 0.98))
    open(os.path.join(out, f"{tag}_level.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    save(fig, f"{tag}_level", out)


def collapse(out, tag, fns):
    pool = {}
    for fn in fns:
        for r in csv.DictReader(open(fn)):
            if r.get("rep", "0") in ("0", ""):
                pool.setdefault((r["case"], int(round(float(r["xi"]) / float(r["xi_h"])))), {})[r["tag"]] = r
    ns = sorted({n for _, n in pool})
    one = {n: np.load(os.path.join(HERE, f"surrogate_curve_N{n}.npz")) for n in ns}
    q = np.load(os.path.join(HERE, "surrogate_curve_N1_H250.npz"))
    edges = lambda d, bound: d["edge"][list(d["bounds"]).index(bound)]
    fits = {}
    for b in (BOUND, BOUND12):
        v = next(l.split() for l in open(os.path.join(HERE, "surrogate_fit.txt")) if l.startswith(f"fit {b:.0e} half"))
        fits[b] = float(v[4]), float(v[6])
    fitted = lambda g, b: fits[b][0] + fits[b][1] * g ** -0.5
    lines, miss, pts = [f"# heatmap.py collapse: {' '.join(fns)}",
                        "# the 1e-6 and 1e-12 edges in xi; 2D interpolated between the bracket's rungs"], [], []
    for name, b in (("edge6", BOUND), ("edge12", BOUND12)):
        for c, n in sorted(pool):
            for g in sorted({float(r["gamma"]) for r in pool[(c, n)].values()}):
                e, lo, hi = fold_edge(*ladder(pool[(c, n)].values(), g), b)
                e1 = float(edges(one[n], b)[np.argmin(np.abs(one[n]["gamma"] - g))])
                lines.append(f"{name} {c} gamma {g:6.4f} N {n} xi {e:7.4f} bracket {lo:7.4f} {hi:7.4f} 1D {e1:7.4f} "
                             f"ratio {e / e1:.3f} fit {e / fitted(g, b):.3f}")
                if np.isfinite(e):
                    pts.append((b, c, n, g, e, lo, hi))
                elif b == BOUND:
                    miss.append(f"{CASE[c]}, $N={n}$ at {g:.3g}")
    both = {g for b, c, _, g, *_ in pts if b == BOUND and c == "zalesak"}
    cases = [c for c in ("drop", "zalesak") if any(p[1] == c for p in pts)]
    mark = {"drop": dict(marker="o", mec="white"), "zalesak": dict(marker="D", mfc="white")}

    def panel(ax, over_dx, z=1.0):
        """The edges over H/N (with the central-difference line, N = 1 and the fit) or over H; z scales the marks."""
        for k, n in enumerate(ns):
            col, d = PALETTE[f"phase{k + 1}"], 1 if over_dx else n
            ax.plot(one[n]["gamma"], edges(one[n], BOUND12) / d, color=col, lw=1.3 * z, alpha=0.45, zorder=1.5)
            ax.plot(one[n]["gamma"], edges(one[n], BOUND) / d, color=col, lw=2.2 * z)
        if over_dx:
            g = np.geomspace(1 / 40, 2.5, 200)
            ax.plot(g, (1 + 1 / g) / 2, **{**CDL, "lw": 1.4 * z})
            ax.plot(q["gamma"], edges(q, BOUND), color=N1_COL, lw=2.2 * z)
            ax.plot(g, fitted(g, BOUND), color=INK, ls=(0, (1, 1.6)), lw=1.8 * z)
        for b, c, n, g, e, lo, hi in pts:
            if b != BOUND:
                continue
            k, d = ns.index(n), 1 if over_dx else n
            shift = k - (len(ns) - 1) / 2 + (0 if g not in both else len(ns) / 2 * (1 if c == "drop" else -1))
            x, col = g * 1.085 ** shift, PALETTE[f"phase{k + 1}"]
            ax.plot([x, x], [lo / d, hi / d], color=col, lw=1.3 * z, solid_capstyle="butt", zorder=3)
            ax.plot([x, x], [lo / d, hi / d], "_", color=col, ms=7 * z, mew=1.3 * z, zorder=3)
            ax.plot(x, e / d, ls="", ms=(6.5 if c == "drop" else 5.2) * z, zorder=4,
                    **{"color": col, "mec": col, "mew": 1.0 * z, **mark[c]})
        yt = (0.5, 1, 2, 4, 8, 16) if over_dx else (0.1, 0.2, 0.4, 0.8)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([2.0 ** -i for i in range(5, -2, -1)], ["1/32", "1/16", "1/8", "1/4", "1/2", "1", "2"])
        ax.set_yticks(yt, [f"{t:g}" for t in yt])
        ax.minorticks_off()
        ax.set_xlabel("$\\gamma/u_{\\max}$")

    def handles(over_dx, z, long):
        h = [Line2D([], [], color=PALETTE[f"phase{k + 1}"], lw=2.2 * z, label=f"$N={n}$") for k, n in enumerate(ns)]
        if over_dx:
            h.append(Line2D([], [], color=N1_COL, lw=2.2 * z, label="$N=1$: central differences, measured" if long else
                            "$N=1$ (central differences)"))
        h += [Line2D([], [], color=INK, lw=2.2 * z, label="1D model, $\\leq10^{-6}$"),
              Line2D([], [], color=INK, lw=1.3 * z, alpha=0.45, label="1D model, $\\leq10^{-12}$")]
        for c in cases:
            h.append(Line2D([], [], ls="", ms=(6.5 if c == "drop" else 5.2) * z, label={"drop": "2D drop", "zalesak": "2D Zalesak"}[c]
                            + (", $\\leq10^{-6}$" + (", bar: the rungs around it" if c == "drop" else "") if long else ""),
                            **{"color": INK, "mec": INK, "mew": 1.0 * z, **mark[c]}))
        if over_dx:
            a, b = fits[BOUND]
            h += [Line2D([], [], label="$(1+u_{\\max}/\\gamma)/2$" + (", central differences, sufficient" if long else ""),
                         **{**CDL, "lw": 1.4 * z}),
                  Line2D([], [], color=INK, ls=(0, (1, 1.6)), lw=1.8 * z, label=("fit to $10^{-6}$: " if long else "")
                         + f"${a:.2f}+{b:.2f}\\,(u_{{\\max}}/\\gamma)^{{1/2}}$")]
        return h

    fig, axs = plt.subplots(1, 2, figsize=(13.2, 6.1))
    for ax, dx, yl, t in ((axs[0], False, "$\\varepsilon/H$", "Width over the element size"),
                          (axs[1], True, "$\\xi=N\\varepsilon/H$", "Width over the mean node spacing")):
        panel(ax, dx)
        ax.set_ylabel(yl)
        ax.set_title(t, fontsize=13, loc="left")
    fig.legend(handles=handles(True, 1.0, True), loc="lower center", ncol=4, frameon=False, fontsize=10,
               columnspacing=1.6, handletextpad=0.5)
    if miss:
        fig.text(0.01, 0.125, "Not bracketed by its rungs: " + "; ".join(miss), fontsize=9.5)
    fig.suptitle("The thinnest interface with an overshoot of at most $10^{-6}$, and of at most $10^{-12}$", fontsize=14,
                 x=0.01, y=0.985, ha="left")
    fig.tight_layout(rect=(0, 0.155 if miss else 0.12, 1, 0.98))
    open(os.path.join(out, f"{tag}_collapse.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    save(fig, f"{tag}_collapse", out)
    with plt.rc_context(PAPER_RC):
        for dx, name, yl in ((False, "eps_over_H", "$\\varepsilon/H$"), (True, "eps_over_dx", "$\\varepsilon/(H/N)$")):
            fig, ax = plt.subplots(figsize=PAPER_SIZE)
            panel(ax, dx, 0.6)
            ax.set_ylabel(yl)
            ax.legend(handles=handles(dx, 0.6, False), loc="upper right", frameon=False, handlelength=1.8,
                      labelspacing=0.25, borderaxespad=0.0)
            fn = os.path.join(out, f"{tag}_paper_{name}.pdf")
            fig.savefig(fn, bbox_inches=None)
            plt.close(fig)
            print("wrote", fn)


if __name__ == "__main__":
    args = sys.argv[1:]
    label = None
    if "--label" in args:
        k = args.index("--label")
        label = args[k + 1]
        del args[k:k + 2]
    axis = "xi"
    if "--axis" in args:
        k = args.index("--axis")
        axis = args[k + 1]
        del args[k:k + 2]
    if args and args[0] == "sweep" and len(args) >= 3:
        sweep(args[1], args[2], args[3] if len(args) > 3 else None, label, axis)
    elif args and args[0] == "maps" and len(args) >= 4:
        maps(args[1], args[2], args[3:])
    elif args and args[0] == "edge" and len(args) >= 4:
        edge(args[1], args[2], args[3:])
    elif args and args[0] == "shape" and len(args) >= 4:
        os.makedirs(args[1], exist_ok=True)
        shape(args[1], args[2], args[3:])
    elif args and args[0] == "level" and len(args) >= 4:
        os.makedirs(args[1], exist_ok=True)
        level(args[1], args[2], args[3:])
    elif args and args[0] == "collapse" and len(args) >= 4:
        os.makedirs(args[1], exist_ok=True)
        collapse(args[1], args[2], args[3:])
    elif args and args[0] == "fold" and len(args) >= 4:
        os.makedirs(args[1], exist_ok=True)
        fold(args[1], args[2], args[3:])
    else:
        sys.exit(__doc__)
