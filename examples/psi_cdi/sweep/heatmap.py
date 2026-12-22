"""heatmap.py: the (xi, gamma/u_max) heatmaps of a Neko sweep, in post/style.py; xi = N eps/H.

usage: heatmap.py sweep <results.csv> <tag> [case] [--label TEXT] [--axis xi|eps]
                                                   -> <csv dir>/figs/<tag>_<case>_{bounded,shape,more}.*
       heatmap.py edge <out dir> <tag> <results.csv>...  -> <out dir>/<tag>_<case>_edge.*
       heatmap.py fold <out dir> <tag> <results.csv>...  -> <out dir>/<tag>_fold.{png,pdf,svg,txt}
       heatmap.py shape <out dir> <tag> <results.csv>... -> <out dir>/<tag>_shape.{png,pdf,svg,txt}

--axis: the vertical axis, xi (default) or eps/H (the pilots' committed figures).
edge: one map per case of the bounded edge of every csv (one N each) on the shared (xi, gamma/u_max) plane: per
      gamma column, the smallest xi bounded at every xi above it (worst <= 1e-6), drawn as a step line per N.
fold: the fold test (README, § The fold test), one csv per N of `gen_sweep.py ladder` cells: worst against xi, one
      curve per N, a panel per gamma/u_max, the 1D surrogate's curve (surrogate_curve_N<N>.npz) dashed where it
      exists (the drop only). Per gamma and N, the edge xi* (worst <= 1e-6 from there up; log-log interpolated between the two rungs
      that bracket it) and the shift xi*(N)/xi*(5); also the least-squares log-xi shift of the whole curve onto
      N = 5's (worst clipped at FOLD_FLOOR, at least 3 points in N = 5's range). <tag>_fold.txt holds the numbers.
shape: the same ladder csvs, shape error against xi, one curve per N, a column per gamma/u_max: E_s (a zero, no node
      between the two curves, is an open marker on the panel's floor) and d_mean/H; cells with worst > 1e-6 are
      faded. <tag>_shape.txt: for d_mean, d_mean/d_mean0 and E_r, per gamma and N, the least-squares log-xi shift
      onto N = 5's curve (as fold), its rms in log10, the rms at no shift, and the mean ratio to N = 5 at equal xi.

Every map prints its value in each cell; files are .png, .pdf and .svg.
Per case in the csv (or only [case]: zalesak | drop), repeat cells (rep = 1) left out:
         bounded  the worst violation of [0, 1] in classes, with the crossover line of Mirjalili, Ivey & Mani
                  (2020), eps/dx >= (1 + u_max/gamma)/2: their boundedness condition for second-order central
                  differences on a uniform mesh (proved with explicit Euler, tested with RK2-RK4). It is drawn at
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


def sweep_case(rows, case, tag, label, out, axis="xi"):
    n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
    key, ylab = AXIS[axis]
    x = np.array(sorted({float(r["gamma"]) for r in rows}))
    y = np.array(sorted({float(r[key]) for r in rows}))
    W, Er, Es, Ev, D = (np.full((len(y), len(x)), np.nan) for _ in range(5))
    fail = {}
    for r in rows:
        ij = (list(y).index(float(r[key])), list(x).index(float(r["gamma"])))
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
    ax.plot(g, (1 / g + 1) / (2 * (n if axis == "eps" else 1)), **MIR)
    h, l = [Line2D([], [], **MIR)], ["Mirjalili et al. (2020), central FD at $\\Delta x=H/N$"]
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


def bounded_edge(rows):
    """Per gamma, the smallest xi such that every completed cell at xi and above is bounded (nan: none)."""
    out = {}
    for g in sorted({float(r["gamma"]) for r in rows}):
        col = sorted((float(r["xi"]), r) for r in rows if float(r["gamma"]) == g)
        edge = np.nan
        for xi, r in reversed(col):
            if r.get("status", "ok") != "ok" or not num(r, "worst") <= BOUND:
                break
            edge = xi
        out[g] = edge
    return out


def edge(out, tag, fns):
    sets = []
    for fn in fns:
        rows = [r for r in csv.DictReader(open(fn)) if r.get("rep", "0") in ("0", "")]
        n = int(round(float(rows[0]["xi"]) / float(rows[0]["xi_h"])))
        sets.append((n, rows))
    sets.sort(key=lambda t: t[0])
    for case in sorted({r["case"] for _, rows in sets for r in rows}):
        allr = [r for _, rows in sets for r in rows if r["case"] == case]
        x = np.array(sorted({float(r["gamma"]) for r in allr}))
        y = np.array(sorted({float(r["xi"]) for r in allr}))
        ex, ey = edges(x), edges(y)
        fig, ax = plt.subplots(figsize=(8.0, 6.2))
        h, l = [], []
        for k, (n, rows) in enumerate(sets):
            e = bounded_edge([r for r in rows if r["case"] == case])
            # step line on the cell edges below each column's lowest bounded xi
            xs, ys = [], []
            for j, g in enumerate(x):
                v = e.get(g, np.nan)
                yv = ey[list(y).index(v)] if np.isfinite(v) else ey[-1]
                xs += [ex[j], ex[j + 1]]
                ys += [yv, yv]
            col = PALETTE[f"phase{k + 1}"]
            ax.plot(xs, ys, color=col, lw=2.2)
            h.append(Line2D([], [], color=col, lw=2.2))
            l.append(f"$N={n}$")
        g = np.geomspace(ex[0], ex[-1], 200)
        ax.plot(g, (1 / g + 1) / 2, **MIR)
        h.append(Line2D([], [], **MIR))
        l.append("Mirjalili et al. (2020), central FD at $\\Delta x=H/N$")
        axes(ax, x, y, f"{CASE.get(case, case)}: bounded above each line (worst $\\leq 10^{{-6}}$)")
        ax.grid(True, color=PALETTE["guide"], lw=0.6)
        ax.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, -0.12), frameon=False, fontsize=10, ncol=len(h))
        fig.tight_layout()
        save(fig, f"{tag}_{case}_edge", out)


FOLD_FLOOR = 1e-13                      # fold: worst below this is round-off (and 0 prints as 0)


def fold_edge(x, w):
    """xi* on one ladder: (value, lo, hi). lo, hi bracket it; nan where the ladder does not."""
    bad = np.where(~(w <= BOUND))[0]
    if not bad.size:
        return np.nan, np.nan, x[0]                   # bounded at every rung: xi* <= x[0]
    i = bad[-1]
    if i == len(x) - 1:
        return np.nan, x[-1], np.nan                  # unbounded at the top rung
    la, lb = np.log10(max(w[i], FOLD_FLOOR)), np.log10(max(w[i + 1], FOLD_FLOOR))
    f = (la - np.log10(BOUND)) / (la - lb) if la > lb else 0.5
    return float(np.exp(np.log(x[i]) + f * (np.log(x[i + 1]) - np.log(x[i])))), x[i], x[i + 1]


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
            col = sorted((float(r["xi"]), num(r, "worst") if r.get("status", "ok") == "ok" else np.inf)
                         for r in rows if float(r["gamma"]) == g)
            data[(g, n)] = (np.array([c[0] for c in col]), np.array([c[1] for c in col]))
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
    elif args and args[0] == "edge" and len(args) >= 4:
        edge(args[1], args[2], args[3:])
    elif args and args[0] == "shape" and len(args) >= 4:
        os.makedirs(args[1], exist_ok=True)
        shape(args[1], args[2], args[3:])
    elif args and args[0] == "fold" and len(args) >= 4:
        os.makedirs(args[1], exist_ok=True)
        fold(args[1], args[2], args[3:])
    else:
        sys.exit(__doc__)
