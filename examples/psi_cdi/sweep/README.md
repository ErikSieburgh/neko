# The (ξ, γ/u_max) sweep

How the CDI parameters set boundedness and shape error, on one plane shared by N = 3, 5 and 7: $\xi=N\varepsilon/H$,
the width over the mean GLL spacing, against $\gamma/u_{\max}$.

**The rule under test:** choose $\varepsilon=\xi H/N$ with the smallest ξ whose overshoot you accept. N folds into ξ for
*choosing* ε. The *size* of the shape error does not fold: it is reported per N.

| worst overshoot of φ outside [0, 1] | verdict |
|---|---|
| ≤ 1e-12, about machine precision | the target |
| ≤ 1e-6 | acceptable |
| between 1e-6 and 1e-3 | **open:** for the user and collaborators to decide |
| above 1e-3 | not acceptable |

The ξ from which the worst stays at or below each level, from the ladders at H = 1/50 (log-interpolated between rungs
×1.2 apart):

<!-- results: labels=3 -->
| case | γ/u_max | N | 1e-3 | 1e-6 | 1e-12 |
|---|---|---|---|---|---|
| drop | 1/8 | 3 | 1.06 <!-- src: logs/fold/figs/drop_fold.txt#line:edge3 gamma 0.1250 N 3!pick=2 --> | 1.35 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 3!pick=2 --> | 1.74 <!-- src: logs/fold/figs/drop_fold.txt#line:edge12 gamma 0.1250 N 3!pick=2 --> |
| drop | 1/8 | 5 | < 0.95 <!-- src: logs/fold/figs/drop_fold.txt#line:edge3 gamma 0.1250 N 5!pick=2 --> | 1.27 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2 --> | 1.59 <!-- src: logs/fold/figs/drop_fold.txt#line:edge12 gamma 0.1250 N 5!pick=2 --> |
| drop | 1/8 | 7 | < 0.98 <!-- src: logs/fold/figs/drop_fold.txt#line:edge3 gamma 0.1250 N 7!pick=2 --> | 1.26 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 7!pick=2 --> | 1.63 <!-- src: logs/fold/figs/drop_fold.txt#line:edge12 gamma 0.1250 N 7!pick=2 --> |
| drop | 1 | 3 | 0.63 <!-- src: logs/fold/figs/drop_fold.txt#line:edge3 gamma 1.0000 N 3!pick=2 --> | 0.77 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 3!pick=2 --> | 0.87 <!-- src: logs/fold/figs/drop_fold.txt#line:edge12 gamma 1.0000 N 3!pick=2 --> |
| drop | 1 | 5 | 0.68 <!-- src: logs/fold/figs/drop_fold.txt#line:edge3 gamma 1.0000 N 5!pick=2 --> | 0.81 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> | 0.95 <!-- src: logs/fold/figs/drop_fold.txt#line:edge12 gamma 1.0000 N 5!pick=2 --> |
| drop | 1 | 7 | 0.73 <!-- src: logs/fold/figs/drop_fold.txt#line:edge3 gamma 1.0000 N 7!pick=2 --> | 0.86 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 7!pick=2 --> | 0.99 <!-- src: logs/fold/figs/drop_fold.txt#line:edge12 gamma 1.0000 N 7!pick=2 --> |
| Zalesak | 1/8 | 3 | 0.95 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 3!pick=2 --> | 1.15 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=2 --> | not reached, ≤ 1.63 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge12 gamma 0.1250 N 3!pick=2 --> |
| Zalesak | 1/8 | 5 | 0.93 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 5!pick=2 --> | 1.11 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=2 --> | not reached, ≤ 1.77 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge12 gamma 0.1250 N 5!pick=2 --> |
| Zalesak | 1/8 | 7 | 0.98 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 7!pick=2 --> | 1.13 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=2 --> | not reached, ≤ 1.83 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge12 gamma 0.1250 N 7!pick=2 --> |

- "<": already below 1e-3 at the ladder's lowest rung. "Not reached, ≤": no rung reaches it, up to this ξ.
- **At γ/u_max 1/8, ξ = 1.4 keeps both cases at or below 1e-6 at every N.** At γ/u_max 1 the drop needs only 0.9.
- **No Zalesak cell reaches 1e-12, and a larger ξ does not help.** Above the 1e-6 edge its worst stays at 3.7e-7 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p3596_g0p12500!pick=7 -->–8.2e-7 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p6315_g0p12500!pick=7 --> at N = 3,
  1.0e-9 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p2311_g0p12500!pick=7 -->–2.1e-8 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p7727_g0p12500!pick=7 --> at N = 5 and 5.4e-12 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p5281_g0p12500!pick=7 -->–5.3e-10 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p8337_g0p12500!pick=7 --> at N = 7 (§ The fold test). The cause is not known. So the 1e-12
  edge exists only for the drop so far.
- **For a flow that strains the interface these ξ are too low:** at N = 5 Rider–Kothe needs about 1.5 times the curve's (§ Three checks on egidius; other N: § Rider–Kothe at other N).
- Over all γ/u_max: § The curve. Limits: § What the rule does not cover.

Two cases: Zalesak's disk (`../zalesak_disk`) and the diagonal drop (`../advecting_drop`); Rider–Kothe (`../rider_kothe`) has only a ladder. Every cell is one Neko run.

## Files

| file | what it does |
|---|---|
| `gen_sweep.py pilot\|full\|ladder\|edge\|hcheck <root> --N n [--H 1/K] [--c0 c] [--case c] [--low n]` | writes `<root>/{zalesak,drop,rk}/<tag>/<tag>.case` and `<root>/manifest.csv` (pilot: 18 cells; full: 112; ladder: 12 for the drop, 6 for Zalesak with `--case zalesak`, § The fold test, 12 for Rider–Kothe with `--case rk`, § Rider–Kothe at other N; edge: 70, § The edge ladders; hcheck: 10, § The H check) |
| `run_sweep.sh build <root>` | writes `<root>/box.nmsh` with genmeshbox, 1/H elements per side as the manifest has it, makeneko each case from `common/psi_cdi.f90` and its `.f90`, links `./neko` into every cell, writes `<root>/dirlist.txt` |
| `run_sweep.sh cell <root> <k>` / `all <root>` | runs manifest row k (or every row, then `measure`) with `$LAUNCH` (default `mpirun --bind-to none -np 1`), then writes the cell's `output/MANIFEST` |
| `run_sweep.sh measure <root>` / `maps <root>` | `measure_sweep.py <root>` (scores, then maps) / only the maps from `<root>/results.csv`; `$PYTHON` (default `python3`) runs both |
| `run_sweep.sh manifest <root>` | writes `output/MANIFEST` in every cell run by another launcher (a job array over `dirlist.txt`) |
| `measure_sweep.py <root> [out.csv] [--no-maps]` | E_r, E_s, E_v, E_sharp, worst overshoot, zspread, contour distance d_mean/d_max/d_mean0 → `<root>/results.csv` (a run of only part of its full time: status `partial`, worst and zspread only), then `heatmap.py sweep` on it |
| `arrhenius.slurm <root>` | the cells as an Arrhenius GPU job array, 4 cells per task, one per GH200 |
| `measure.slurm <root>` | `measure_sweep.py` as an Arrhenius CPU job (partition fat, `$WORK/apps/venv-neko-post`) |
| `heatmap.py sweep <csv> <tag> [case] [--label TEXT] [--axis xi\|eps]` | per case, next to the csv in `figs/`: `<tag>_<case>_bounded` (worst overshoot), `_shape` ($E_s$), `_more` ($E_r$, $\lvert E_v\rvert$, $d_{mean}/H$) |
| `heatmap.py maps <dir> <tag> <csv>...` | paper figures, a cell per simulation: one file per case and N (several csvs of one N are pooled), `<dir>/<tag>_<case>_N<n>_{overshoot,E_r,d_mean}`, and all of them in one figure, `<dir>/<tag>_maps_*`; the error maps show the bounded cells only |
| `heatmap.py edge <dir> <tag> <csv>...` | per case, the three overshoot edges (1e-12, 1e-6, 1e-3) of every csv (one N each) on the shared (ξ, γ/u_max) plane; a note lists the edges the grid does not reach |
| `heatmap.py fold <dir> <tag> <csv>...` | the fold test: worst against ξ, a curve per N (ladder csvs), a panel per γ/u_max; each N's edge ξ* and its shift onto N = 5, and its 1e-3 and 1e-12 edges → `<dir>/<tag>_fold.{png,pdf,svg,txt}` |
| `heatmap.py shape <dir> <tag> <csv>...` | the fold test's shape error: $E_s$ and $d_{mean}/H$ against ξ, a curve per N, a column per γ/u_max; the `.txt` has each curve's shift onto and ratio to N = 5, also for $E_r$ → `<dir>/<tag>_shape.{png,pdf,svg,txt}` |
| `heatmap.py level <dir> <tag> <csv>...` | the ladders' $E_r$ against ξ, raw and over its value at ξ = 1.2; the `.txt` has each error over its ladder minimum at ξ 1.0–1.3 and how well the curves collapse with one height per N → `<dir>/<tag>_level.{png,pdf,svg,txt}` |
| `surrogate1d.py map --N n` | the 1D prediction → `surrogate_map_N<n>.{npz,txt}`; `gen_sweep.py full` places the repeat cells from it |
| `heatmap.py collapse <dir> <tag> <csv>...` | the main figure: the 1e-6 edges on ε/H and on ξ, 1D and 2D (`edge` or `ladder` csvs), the 1D 1e-12 edges beside them, with the central-difference line, the N = 1 edge and the fit → `<dir>/<tag>_collapse.{png,pdf,svg,txt}`; also one PDF per panel for the paper, `<tag>_paper_eps_over_{H,dx}.pdf` |
| `surrogate1d.py curve --N n [--H 1/K] [--out dir]` | worst against ξ (×1.05 apart) at the seven γ/u_max, its three edges over the run and over its first 5 %, and ξ* → `surrogate_curve_N<n>.{npz,txt}`; `gen_sweep.py ladder` centres on the N = 5 ξ*, `edge` on the 1e-12 edge |
| `surrogate1d.py fit [--out dir]` | the edges' fit in u_max/γ, their spread over N and H, and the gain over N = 1 → `surrogate_fit.txt` |
| `surrogate1d.py settle` | does the 1e-6 edge keep moving with the run length? N = 1, 3, 5, and N = 1 at the node counts of N = 3 and 7 → `surrogate_settle.txt` |
| `pilots/pilot_N{5,6,7}.csv`, `timing_N*.txt`, `manifest_N*.csv` | the 3×3 pilot cells of both cases, their timings and generator manifests, from the old branch (§ The pilots (old code)) |
| `pilots/figs/` | the pilots' maps (§ The pilots (old code)) |

`NEKO_REPO` is the repository root the scripts read. Its default is this checkout. No script writes into it.
`measure_sweep.py` scores through `../post/`, which reads only outputs with a `MANIFEST` (`../post/io.py`).

## The grid

| | |
|---|---|
| Zalesak | one rotation, T = 2; u_max = π/√2 at the domain corners (`zalesak_disk.f90`) |
| drop | R = 0.25, u = (1, 1)/√2, one diagonal period, T = √2; u_max = 1 (`advecting_drop.f90`) |
| ξ = N ε/H | 0.5, 0.674, 0.9085, 1.2245, 1.651, 2.2255, 3.0 at every N: seven log-spaced (`gen_sweep.py`, `XI`); at N = 5 this is ε/H 0.1–0.6 |
| γ/u_max | 1/32, 1/16, 1/8, 1/4, 1/2, 1, 2 (`GAM`) |
| repeats | 7 per case, one per γ column on the first row `surrogate_map_N<N>.npz` predicts bounded, at Δt × 0.99875 (`rep = 1`, tag `_r`) |
| pilot | ξ ∈ {0.5, 1.2245, 3.0} × γ/u_max ∈ {1/8, 1/2, 2} (`PILOT`); the old pilots ran ε/H {0.1, 0.2449, 0.6} at every N |

Fixed in every cell (`gen_sweep.py`): H = 1/50 on the unit square, 50×50×1 elements (`--H` changes it, for § The H check); BDF3/EXT3; dealias on;
`reinitialize` false, so ψ at t = 0 is the inverse tanh map of φ and is then transported; `svv_psi` c0 = 0.1 at
N/2; φ's solver tolerance 1e-12; frames at t = 0 and T only; the `bnd` log line every 100 steps
(`LOG_EVERY` in `../common/psi_cdi.f90`). Every other key comes from `zalesak_e0p2449_g0p5.case` and
`drop_e0p2449_g0p5.case`. The N = 5 Zalesak cell at ξ 1.2245, γ/u_max 1/2 equals the shipped
`zalesak_e0p2449_g0p5.case` except for the mesh path and the output directory.

Δt is the same for every grid cell of one N. It is the N = 5 step count scaled by h_GLL,min(5)/h_GLL,min(N) (and by 1/H), so the
compression number γ u_max Δt / h_GLL,min at γ/u_max = 2 changes by at most 0.0002 across N, and stays below the 0.05 that
`psi_cdi.f90` enforces (`C_COMP_MAX`):

| N | Zalesak steps / Δt | drop steps / Δt | compression number at γ/u_max = 2 (Zalesak / drop) | s per cell (Zalesak / drop) | 112 cells, GPU-h |
|---|---|---|---|---|---|
| 3 | 34100 / 5.87e-5 | 12300 / 1.15e-4 | 0.0471 / 0.0416 | 90 / 35 | 2 |
| 5 | 80000 / 2.50e-5 | 28800 / 4.91e-5 | 0.0473 / 0.0418 | 793 / 239 | 16 |
| 7 | 146600 / 1.36e-5 | 52800 / 2.68e-5 | 0.0473 / 0.0418 | 3296 / 1056 | 68 |

Steps, Δt and compression numbers: `gen_sweep.py` output. Seconds: the mean over the ladder cells of § The fold test
(`../logs/fold/*/timing.txt`), host egidius (RTX 3090), one cell at a time.

**The order.** First § The edge ladders, about 1.3 GPU-h: they are cheap and show the curve. Then three steps. All run on
Arrhenius (§ Running); a run on egidius needs the user's OK.
1. The full grid at N = 3 and N = 5, about 18 GPU-h.
2. § The H check, about 9 GPU-h.
3. The full grid at N = 7, about 68 GPU-h, only if step 2 passes its criterion. Otherwise stop and ask the user.

**No N = 6.** It costs about 30 GPU-h, its $E_s$ counts nodes (§ The pilots), and with N = 5 and 7 it spans only ×1.4 in N;
N = 3, 5, 7 span ×2.3.

## Why ξ

- **The overshoot edges line up on ξ across N.** The 1e-6 edge does to within ×1.07 on the drop and ×1.04 on Zalesak
  (§ The fold test). The 1e-3 edge on Zalesak is at ξ 0.95 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 3!pick=2 -->, 0.93 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 5!pick=2 --> and 0.98 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 7!pick=2 --> at N = 3, 5, 7. The drop's 1e-12 edge lines up to within ×1.10 <!-- src: =a/b; a=logs/fold/figs/drop_fold.txt#line:edge12 gamma 0.1250 N 3!pick=2; b=logs/fold/figs/drop_fold.txt#line:edge12 gamma 0.1250 N 5!pick=2 -->. In the 1D surrogate the smallest
  row bounded to 1e-6 also moves little with N on ξ:

| γ/u_max | smallest bounded ξ, N = 3 | N = 5 | N = 7 |
|---|---|---|---|
| 1/8 | 1.80 <!-- src: =3*a; a=sweep/surrogate_map_N3.txt#line:eps/H 0.6000!pick=0 --> | 1.65 <!-- src: =5*a; a=sweep/surrogate_map_N5.txt#line:eps/H 0.3302!pick=0 --> | 1.71 <!-- src: =7*a; a=sweep/surrogate_map_N7.txt#line:eps/H 0.2449!pick=0 --> |
| 2 | 0.99 <!-- src: =3*a; a=sweep/surrogate_map_N3.txt#line:eps/H 0.3302!pick=0 --> | 0.91 <!-- src: =5*a; a=sweep/surrogate_map_N5.txt#line:eps/H 0.1817!pick=0 --> | 0.94 <!-- src: =7*a; a=sweep/surrogate_map_N7.txt#line:eps/H 0.1348!pick=0 --> |

  (`surrogate_map_N*.txt`, `## worst`; its rows are the old ε/H grid, converted here.)
- **On Zalesak the error against ξ has the same form at every N, at a different height** (§ Boundedness and shape
  together). So one ξ serves every N, and the shape maps stay one per N.
- **γ stays γ/u_max.** At a fixed ξ the edge sits at the same γ/u_max at every N, and Δt is scaled per N, so the
  compression number does not change with N.

## The curve

**The claim the sweep must support:** one curve in ξ, as a function of γ/u_max, sets the thinnest bounded interface at every
N tested. It does not say that the thinnest is the best:

| measure | which ξ it favours |
|---|---|
| $E_{sharp}$ | the thinnest, by construction: it is proportional to ε |
| Zalesak's $E_s$ and $E_r$ | small ξ, partly below the bounded edge |
| the drop's $E_r$ and $d_{mean}$ | large ξ: both fall as ξ grows |

The numbers are in § Boundedness and shape together.

![the 1e-6 and 1e-12 edges on ε/H and on ξ](figs/edges_collapse.png)

**The main curve is the 1e-6 edge;** the 1e-12 edge stands beside it. The target for choosing ε does not change: 1e-12 is
the aim, 1e-6 is acceptable. The edges in ξ, from the 1D surrogate at H = 1/50 (N = 1: H = 1/250, the node count of N = 5)
(`surrogate1d.py curve`):

<!-- results: labels=1 -->
| γ/u_max | N = 3, 1e-6 | N = 5, 1e-6 | N = 7, 1e-6 | N = 1, 1e-6 | $(1+u_{\max}/\gamma)/2$ | N = 3, 1e-12 | N = 5, 1e-12 | N = 7, 1e-12 |
|---|---|---|---|---|---|---|---|---|
| 1/32 | 2.57 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-06 gamma 0.0312!pick=2 --> | 2.30 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-06 gamma 0.0312!pick=2 --> | 2.14 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-06 gamma 0.0312!pick=2 --> | 3.30 <!-- src: sweep/surrogate_curve_N1_H250.txt#line:edge 1e-06 gamma 0.0312!pick=2 --> | 16.5 <!-- src: =0.5*(1+1/a); a=sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.0312!pick=1 --> | 2.75 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 0.0312!pick=2 --> | 2.88 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.0312!pick=2 --> | 2.96 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-12 gamma 0.0312!pick=2 --> |
| 1/16 | 2.05 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-06 gamma 0.0625!pick=2 --> | 1.86 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-06 gamma 0.0625!pick=2 --> | 1.76 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-06 gamma 0.0625!pick=2 --> | 2.71 <!-- src: sweep/surrogate_curve_N1_H250.txt#line:edge 1e-06 gamma 0.0625!pick=2 --> | 8.5 <!-- src: =0.5*(1+1/a); a=sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.0625!pick=1 --> | 2.26 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 0.0625!pick=2 --> | 2.34 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.0625!pick=2 --> | 2.27 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-12 gamma 0.0625!pick=2 --> |
| 1/8 | 1.58 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-06 gamma 0.1250!pick=2 --> | 1.43 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-06 gamma 0.1250!pick=2 --> | 1.42 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-06 gamma 0.1250!pick=2 --> | 2.22 <!-- src: sweep/surrogate_curve_N1_H250.txt#line:edge 1e-06 gamma 0.1250!pick=2 --> | 4.5 <!-- src: =0.5*(1+1/a); a=sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.1250!pick=1 --> | 1.77 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 0.1250!pick=2 --> | 1.79 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.1250!pick=2 --> | 1.76 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-12 gamma 0.1250!pick=2 --> |
| 1/4 | 1.24 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-06 gamma 0.2500!pick=2 --> | 1.18 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-06 gamma 0.2500!pick=2 --> | 1.18 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-06 gamma 0.2500!pick=2 --> | 1.63 <!-- src: sweep/surrogate_curve_N1_H250.txt#line:edge 1e-06 gamma 0.2500!pick=2 --> | 2.5 <!-- src: =0.5*(1+1/a); a=sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.2500!pick=1 --> | 1.38 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 0.2500!pick=2 --> | 1.39 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.2500!pick=2 --> | 1.38 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-12 gamma 0.2500!pick=2 --> |
| 1/2 | 0.99 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-06 gamma 0.5000!pick=2 --> | 0.99 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-06 gamma 0.5000!pick=2 --> | 1.02 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-06 gamma 0.5000!pick=2 --> | 1.19 <!-- src: sweep/surrogate_curve_N1_H250.txt#line:edge 1e-06 gamma 0.5000!pick=2 --> | 1.5 <!-- src: =0.5*(1+1/a); a=sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.5000!pick=1 --> | 1.09 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 0.5000!pick=2 --> | 1.11 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 0.5000!pick=2 --> | 1.14 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-12 gamma 0.5000!pick=2 --> |
| 1 | 0.83 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-06 gamma 1.0000!pick=2 --> | 0.87 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-06 gamma 1.0000!pick=2 --> | 0.90 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-06 gamma 1.0000!pick=2 --> | 0.91 <!-- src: sweep/surrogate_curve_N1_H250.txt#line:edge 1e-06 gamma 1.0000!pick=2 --> | 1 <!-- src: =0.5*(1+1/a); a=sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 1.0000!pick=1 --> | 0.90 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 1.0000!pick=2 --> | 0.94 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 1.0000!pick=2 --> | 0.99 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-12 gamma 1.0000!pick=2 --> |
| 2 | 0.75 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-06 gamma 2.0000!pick=2 --> | 0.78 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-06 gamma 2.0000!pick=2 --> | 0.84 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-06 gamma 2.0000!pick=2 --> | 0.72 <!-- src: sweep/surrogate_curve_N1_H250.txt#line:edge 1e-06 gamma 2.0000!pick=2 --> | 0.75 <!-- src: =0.5*(1+1/a); a=sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 2.0000!pick=1 --> | 0.81 <!-- src: sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 2.0000!pick=2 --> | 0.84 <!-- src: sweep/surrogate_curve_N5.txt#line:edge 1e-12 gamma 2.0000!pick=2 --> | 0.88 <!-- src: sweep/surrogate_curve_N7.txt#line:edge 1e-12 gamma 2.0000!pick=2 --> |

- **N = 3, 5, 7 share one curve, less tightly at 1e-6 than at 1e-12.** At H = 1/50 the 1e-6 edges agree to within ×1.20 <!-- src: sweep/surrogate_fit.txt#line:spread 1e-06 H 1/50 !pick=3 -->, worst at
  γ/u_max 1/32 (×1.23 <!-- src: sweep/surrogate_fit.txt#line:spread 1e-06 H 1/100 !pick=3 --> at H = 1/100), and to within ×1.11 <!-- src: sweep/surrogate_fit.txt#line:spread 1e-06 H 1/50 !pick=5 --> at 1/8. The 1e-12 edges agree to within ×1.10 <!-- src: sweep/surrogate_fit.txt#line:spread 1e-12 H 1/50 !pick=8 --> at every γ, the 1e-3 edges to within ×1.42 <!-- src: sweep/surrogate_fit.txt#line:spread 1e-03 H 1/50 !pick=3 -->.
- **A fit of the 1e-6 edge:** $\xi=0.55 <!-- src: sweep/surrogate_fit.txt#line:fit 1e-06 half!pick=1 -->+0.32 <!-- src: sweep/surrogate_fit.txt#line:fit 1e-06 half!pick=2 -->\,(u_{\max}/\gamma)^{1/2}$, within ×1.115 <!-- src: sweep/surrogate_fit.txt#line:fit 1e-06 half!pick=4 --> of every point; with a free exponent it is 0.49 <!-- src: sweep/surrogate_fit.txt#line:fit 1e-06 free!pick=3 -->.
  For 1e-12: $0.53 <!-- src: sweep/surrogate_fit.txt#line:fit 1e-12 half!pick=1 -->+0.43 <!-- src: sweep/surrogate_fit.txt#line:fit 1e-12 half!pick=2 -->\,(u_{\max}/\gamma)^{1/2}$, within ×1.07 <!-- src: sweep/surrogate_fit.txt#line:fit 1e-12 half!pick=4 -->. Both are fits, not proofs.
- **2D lies below the 1D curve where it has run,** so the curve is on the safe side. The drop's 1e-6 edges at γ/u_max 1/8 and 1 are
  ×0.86 <!-- src: logs/fold/figs/edges_collapse.txt#line:edge6 drop gamma 0.1250 N 3!pick=6 -->–0.96 <!-- src: logs/fold/figs/edges_collapse.txt#line:edge6 drop gamma 1.0000 N 7!pick=6 --> the 1D ones, Zalesak's at 1/8 ×0.73 <!-- src: logs/fold/figs/edges_collapse.txt#line:edge6 zalesak gamma 0.1250 N 3!pick=6 -->–0.80 <!-- src: logs/fold/figs/edges_collapse.txt#line:edge6 zalesak gamma 0.1250 N 7!pick=6 -->. A CPU test of the drop at N = 3, γ/u_max 1/32 gives
  ×0.85 <!-- src: logs/fold/figs/cpu_N3_collapse.txt#line:edge6 drop gamma 0.0312 N 3!pick=6 -->. § The edge ladders measures the rest.

**What limits the comparison with central differences:**
- **The line $(1+u_{\max}/\gamma)/2$ is sufficient, not the edge** (Mirjalili, Ivey & Mani, JCP 2020). At N = 1 the 1D model is
  second-order central differences, and there the measured 1e-6 edge is also far below the line: ×0.49 <!-- src: sweep/surrogate_fit.txt#line:N1 1e-06 edge over!pick=5 --> of it at γ/u_max 1/8,
  ×0.91 <!-- src: sweep/surrogate_fit.txt#line:N1 1e-06 edge over!pick=8 --> at 1. So the gap between the line and our curve is not a gain from GLL.
- **The gain against the measured N = 1 edge** at 1e-6 is ×1.41 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-06 N 3 edge of N = 1 over it:!pick=5 -->–1.56 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-06 N 7 edge of N = 1 over it:!pick=5 --> at γ/u_max 1/8, ×1.31 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-06 N 3 edge of N = 1 over it:!pick=6 -->–1.39 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-06 N 5 edge of N = 1 over it:!pick=6 --> at 1/4 and ×1.01 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-06 N 7 edge of N = 1 over it:!pick=8 -->–1.10 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-06 N 3 edge of N = 1 over it:!pick=8 --> at 1. At 2 there is none:
  ×0.86 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-06 N 7 edge of N = 1 over it:!pick=9 -->–0.97 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-06 N 3 edge of N = 1 over it:!pick=9 -->. At 1e-12 it is ×1.27 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-12 N 5 edge of N = 1 over it:!pick=5 -->–1.29 <!-- src: sweep/surrogate_fit.txt#line:gain 1e-12 N 7 edge of N = 1 over it:!pick=5 --> at 1/8. With N = 1 at the node count of N = 3 and of N = 7 instead, the 1e-6 gain at 1/8 is
  ×1.34 <!-- src: =a/b; a=sweep/surrogate_settle.txt#line:N 1 H 1/150 T 1:!pick=5; b=sweep/surrogate_curve_N3.txt#line:edge 1e-06 gamma 0.1250!pick=2 --> and ×1.57 <!-- src: =a/b; a=sweep/surrogate_settle.txt#line:N 1 H 1/350 T 1:!pick=6; b=sweep/surrogate_curve_N7.txt#line:edge 1e-06 gamma 0.1250!pick=2 -->.
- **Quote no gain at γ/u_max ≤ 1/16.** There the N = 1 edge has not settled: at 1/32 it is 3.30 <!-- src: sweep/surrogate_curve_N1_H250.txt#line:edge 1e-06 gamma 0.0312!pick=2 --> after T = 1, 3.64 <!-- src: sweep/surrogate_settle.txt#line:N 1 H 1/250 T 2:!pick=4 --> after 2 and 4.00 <!-- src: sweep/surrogate_settle.txt#line:N 1 H 1/250 T 4:!pick=4 --> after 4. From 1/8
  up it has, to within ×1.01, and so have N = 3 and 5 at every γ (`surrogate1d.py settle`).

**Does the edge depend on H?**
- **The 1e-6 edge at N = 5 and 7: no,** at most ×1.02 <!-- src: sweep/surrogate_fit.txt#line:overH 1e-06 N 5 !pick=8 --> between H = 1/25 and 1/100.
- **At N = 3 it does at low γ:** ×1.30 <!-- src: sweep/surrogate_fit.txt#line:overH 1e-06 N 3 !pick=2 --> at γ/u_max 1/32, ×1.13 <!-- src: sweep/surrogate_fit.txt#line:overH 1e-06 N 3 !pick=3 --> at 1/16, ×1.05 <!-- src: sweep/surrogate_fit.txt#line:overH 1e-06 N 3 !pick=4 --> at 1/8, at most ×1.01 <!-- src: sweep/surrogate_fit.txt#line:overH 1e-06 N 3 !pick=5 --> from 1/4 up. That comes from H = 1/25,
  where the interface is so thick that the tail is cut off (next). From H = 1/50 to 1/100 it moves by ×1.02 <!-- src: sweep/surrogate_fit.txt#line:halfH 1e-06 N 3 1/100 over 1/50:!pick=6 --> at most.
- **The 1e-12 edge does at low γ:** up to ×1.52 <!-- src: sweep/surrogate_fit.txt#line:overH 1e-12 N 5 !pick=3 --> (N = 5, γ/u_max 1/16); at γ/u_max ≥ 1/4 at most ×1.11 <!-- src: sweep/surrogate_fit.txt#line:overH 1e-12 N 3 !pick=5 -->.

Two causes, neither a change in the scheme's behaviour:
- **The tail is cut off.** φ falls no lower than about $e^{-a/\varepsilon}$, a the slab's half-width. At large ε that hides the undershoot and
  the worst drops to exactly 0, which lowers the edge.
- **Round-off passes 1e-12 above the edge** at H = 1/100: 3e-12 <!-- src: logs/fold/edge1d/surrogate_curve_N5_H100.txt#line:xi 3.4229!pick=1 --> at ξ 3.42 (N = 5, γ/u_max 1/32), which raises it. The 1e-11 edges are clear of it: at H = 1/100
  they agree across N to within ×1.10 <!-- src: sweep/surrogate_fit.txt#line:spread 1e-11 H 1/100 !pick=9 -->.

## The edge ladders

The drop at all seven γ/u_max, ten ξ ×1.1 apart, the first 5 % of T, H = 1/50 (`gen_sweep.py edge <root> --N n`, 70 cells
per N). Eight are centred on the 1D 1e-12 edge at that N and γ; two lie below them, for the 1e-6 edge (`--low n` changes the two).

- **5 % is enough:** in 1D the first 5 % sets every edge to within 4.4 % <!-- src: =100*(1-a/b); a=sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 0.0625!pick=3; b=sweep/surrogate_curve_N3.txt#line:edge 1e-12 gamma 0.0625!pick=2 --> (`early` in `surrogate_curve_N*.txt`).
- **Cost:** about 1.6 GPU-h for the three N: 5 % of the full drop runs plus about 5 s of start-up per cell.
- **They should bracket both the 1e-12 and the 1e-6 edge.** Without the two low rungs, the 1e-6 edge expected in 2D at N = 5 and 7
  and γ/u_max ≤ 1/8 lies at or below the lowest one.
- The rungs do not reach the 1e-3 edge.

## The fold test

Which ε axis carries the bounded edge from one N to another: $\xi=N\varepsilon/H$, $\varepsilon/H$ or
$\varepsilon/h_{\mathrm{GLL,min}}$. N = 5 to 7 alone spans ×1.4, about one grid row, so the test adds N = 3. Stage 1 is
the drop; Zalesak waits for its verdict.

**The edge.** ξ*(N) is the smallest ξ at which the worst overshoot is ≤ 1e-6, at a fixed γ/u_max. Each hypothesis
predicts $\xi^*(N)=\xi^*(5)\,r(N)$:

| fold on | r(N) | r(3) | r(7) |
|---|---|---|---|
| ξ | 1 | 1 | 1 |
| ε/H | N/5 | 0.6 | 1.4 |
| $\varepsilon/h_{\mathrm{GLL,min}}$ | $N h_{\min}(N)/(5h_{\min}(5))$ | 1.41 <!-- src: =3*a/(5*b); a=sweep/surrogate_curve_N3.txt#line:h_min/H!last; b=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 0.764 <!-- src: =7*a/(5*b); a=sweep/surrogate_curve_N7.txt#line:h_min/H!last; b=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |

$h_{\min}/H$ is 0.2764 <!-- src: sweep/surrogate_curve_N3.txt#line:h_min/H!last -->,
0.1175 <!-- src: sweep/surrogate_curve_N5.txt#line:h_min/H!last --> and 0.0641 <!-- src: sweep/surrogate_curve_N7.txt#line:h_min/H!last -->
at N = 3, 5, 7.

**The predictions, written before the runs.** The anchor ξ*(5) is the 1D surrogate's N = 5 edge
(`surrogate1d.py curve`, ξ ×1.05 apart). The surrogate's own edge at N = 3 and 7 is a fourth prediction: it folds on ξ
within 10 %.

<!-- results: labels=2 -->
| γ/u_max | N | ξ* if ξ | if ε/H | if $\varepsilon/h_{\mathrm{GLL,min}}$ | 1D surrogate | ladder |
|---|---|---|---|---|---|---|
| 1/8 | 3 | 1.49 <!-- src: =a; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> | 0.896 <!-- src: =a*3/5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> | 2.11 <!-- src: =a*3*b/(5*c); a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last; b=sweep/surrogate_curve_N3.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 1.65 <!-- src: sweep/surrogate_curve_N3.txt#line:xi* gamma 0.1250!last --> | 0.871 <!-- src: =a*sqrt(3/5*3*b/(5*c))*1.2**-2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last; b=sweep/surrogate_curve_N3.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last -->–2.17 <!-- src: =a*sqrt(3/5*3*b/(5*c))*1.2**2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last; b=sweep/surrogate_curve_N3.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |
| 1/8 | 5 | 1.49 <!-- src: =a; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> | 1.49 <!-- src: =a*5/5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> | 1.49 <!-- src: =a*5*b/(5*c); a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last; b=sweep/surrogate_curve_N5.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 1.49 <!-- src: sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> | 0.947 <!-- src: =a*1.2**-2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last -->–2.36 <!-- src: =a*1.2**2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> |
| 1/8 | 7 | 1.49 <!-- src: =a; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> | 2.09 <!-- src: =a*7/5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> | 1.14 <!-- src: =a*7*b/(5*c); a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last; b=sweep/surrogate_curve_N7.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 1.42 <!-- src: sweep/surrogate_curve_N7.txt#line:xi* gamma 0.1250!last --> | 0.979 <!-- src: =a*sqrt(7/5*7*b/(5*c))*1.2**-2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last; b=sweep/surrogate_curve_N7.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last -->–2.44 <!-- src: =a*sqrt(7/5*7*b/(5*c))*1.2**2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last; b=sweep/surrogate_curve_N7.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |
| 1 | 3 | 0.873 <!-- src: =a; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> | 0.524 <!-- src: =a*3/5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> | 1.23 <!-- src: =a*3*b/(5*c); a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last; b=sweep/surrogate_curve_N3.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 0.832 <!-- src: sweep/surrogate_curve_N3.txt#line:xi* gamma 1.0000!last --> | 0.509 <!-- src: =a*sqrt(3/5*3*b/(5*c))*1.2**-2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last; b=sweep/surrogate_curve_N3.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last -->–1.27 <!-- src: =a*sqrt(3/5*3*b/(5*c))*1.2**2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last; b=sweep/surrogate_curve_N3.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |
| 1 | 5 | 0.873 <!-- src: =a; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> | 0.873 <!-- src: =a*5/5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> | 0.873 <!-- src: =a*5*b/(5*c); a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last; b=sweep/surrogate_curve_N5.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 0.873 <!-- src: sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> | 0.553 <!-- src: =a*1.2**-2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last -->–1.38 <!-- src: =a*1.2**2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> |
| 1 | 7 | 0.873 <!-- src: =a; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> | 1.22 <!-- src: =a*7/5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> | 0.667 <!-- src: =a*7*b/(5*c); a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last; b=sweep/surrogate_curve_N7.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 0.917 <!-- src: sweep/surrogate_curve_N7.txt#line:xi* gamma 1.0000!last --> | 0.573 <!-- src: =a*sqrt(7/5*7*b/(5*c))*1.2**-2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last; b=sweep/surrogate_curve_N7.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last -->–1.42 <!-- src: =a*sqrt(7/5*7*b/(5*c))*1.2**2.5; a=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last; b=sweep/surrogate_curve_N7.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |

**The ladder** (`gen_sweep.py ladder`): the drop, γ/u_max 1/8 and 1, six ξ ×1.2 apart per (N, γ), centred
(geometric mean) on the two extreme predictions. 12 cells per N, at N = 3, 5, 7. Δt, the compression number and every
other key are the full grid's (§ The grid).

**The reading.** Per γ, each N's curve of log worst against log ξ is shifted in log ξ onto N = 5's; the shift is
$\xi^*(N)/\xi^*(5)$. The ladder step, ×1.2, is the resolution: a hypothesis is kept if the shift is within ×1.2 of its
r(N) at both N and both γ.

**The result.** All 36 cells reached T. ξ* is log-log interpolated between the two rungs that bracket it;
`shift` is ξ*(N)/ξ*(5); `lsq` is the least-squares log-ξ shift of the whole curve onto N = 5's (`heatmap.py fold`):

<!-- results: labels=2 -->
| γ/u_max | N | ξ* | bracket | shift | lsq |
|---|---|---|---|---|---|
| 1/8 | 3 | 1.35 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 3!pick=2 --> | 1.25 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 3!pick=3 -->–1.51 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 3!pick=4 --> | 1.064 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 3!pick=5 --> | 1.073 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 3!pick=6 --> |
| 1/8 | 5 | 1.27 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2 --> | 1.14 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=3 -->–1.36 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=4 --> | 1.000 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=5 --> | 1.000 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=6 --> |
| 1/8 | 7 | 1.26 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 7!pick=2 --> | 1.18 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 7!pick=3 -->–1.41 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 7!pick=4 --> | 0.994 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 7!pick=5 --> | 1.008 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 7!pick=6 --> |
| 1 | 3 | 0.771 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 3!pick=2 --> | 0.734 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 3!pick=3 -->–0.88 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 3!pick=4 --> | 0.951 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 3!pick=5 --> | 0.933 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 3!pick=6 --> |
| 1 | 5 | 0.811 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> | 0.797 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=3 -->–0.956 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=4 --> | 1.000 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=5 --> | 1.000 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=6 --> |
| 1 | 7 | 0.862 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 7!pick=2 --> | 0.824 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 7!pick=3 -->–0.989 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 7!pick=4 --> | 1.064 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 7!pick=5 --> | 1.053 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 7!pick=6 --> |

![worst against ξ, a curve per N](figs/drop_fold.png)

- **The edge folds on ξ.** Every shift lies in 0.951 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 3!pick=5 -->–1.064 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 3!pick=5 -->, inside one ladder step (×1.2) of 1. The ε/H and
  $\varepsilon/h_{\mathrm{GLL,min}}$ predictions miss by ×1.30<!-- src: =a/b; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 7!pick=5; b=logs/fold/figs/drop_fold.txt#line:hypothesis eps/hmin!last -->–1.77 <!-- src: =a/0.6; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 3!pick=5 --> at every (N, γ). Both are out.
- **The whole curve folds too, not only its 1e-6 crossing.** `lsq` agrees with `shift` to within 0.02. At γ/u_max 1
  the N = 3 curve is steeper than N = 5's (rms 0.77 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 3!pick=7 --> decades after the shift),
  but its edge sits at the same ξ.
- **The 2D edge is below the 1D surrogate's**, by ×0.85 <!-- src: =a/b; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=sweep/surrogate_curve_N5.txt#line:xi* gamma 0.1250!last --> at γ/u_max 1/8 and ×0.93 <!-- src: =a/b; a=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2; b=sweep/surrogate_curve_N5.txt#line:xi* gamma 1.0000!last --> at 1 (N = 5). The surrogate gets
  the fold right and the level slightly conservative.
- **Scope:** one case, the smooth drop, and boundedness only. Shape error: § Boundedness and shape together.
- **Cost on egidius (RTX 3090):** 32 <!-- src: logs/fold/N3/timing.txt#line:drop_x0p8713_g0p12500!last -->–37 <!-- src: logs/fold/N3/timing.txt#line:drop_x1p2675_g1p00000!last --> s per cell at N = 3, 230 <!-- src: logs/fold/N5/timing.txt#line:drop_x0p9467_g0p12500!last -->–255 <!-- src: logs/fold/N5/timing.txt#line:drop_x1p3773_g1p00000!last --> s at N = 5, 1011 <!-- src: logs/fold/N7/timing.txt#line:drop_x0p9793_g0p12500!last -->–1139 <!-- src: logs/fold/N7/timing.txt#line:drop_x1p4246_g1p00000!last --> s at N = 7.

### Stage 2: Zalesak

Zalesak's disk at γ/u_max 1/8, N = 3, 5, 7, six ξ ×1.2 apart (`gen_sweep.py ladder --case zalesak`, 18 cells).
It tests the fold under a nonuniform rotation and with slot corners. In the old-code pilots its worst at large ξ is a
floor of 2–4e-7 (§ The pilots), below the 1e-6 edge. Whether the slot corners cause it is a hypothesis; nobody has tested it.

**The predictions, written before the runs.** The 1D surrogate has no geometry, so the anchor ξ*(5) comes from the
drop. Γ = γ u_max uses the domain-corner speed, so the interface sees γ/|u| ≥ (1/8) u_max/(0.4π) =
0.221, at the disk's fastest point
(r = 0.4 from the rotation centre). The drop's N = 5 edges, log-interpolated in γ to that value, give the anchor
(`ZALESAK_XI5` in `gen_sweep.py`). It is a guess at the level only; the ladders span ×2.5 around it.

<!-- results: labels=1 -->
| N | ξ* if ξ | if ε/H | if $\varepsilon/h_{\mathrm{GLL,min}}$ | ladder |
|---|---|---|---|---|
| 3 | 1.12 <!-- src: =a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)); a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> | 0.674 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*3/5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> | 1.59 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*3*c/(5*d); a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2; c=sweep/surrogate_curve_N3.txt#line:h_min/H!last; d=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 0.656 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*sqrt(3/5*3*c/(5*d))*1.2**-2.5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2; c=sweep/surrogate_curve_N3.txt#line:h_min/H!last; d=sweep/surrogate_curve_N5.txt#line:h_min/H!last -->–1.63 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*sqrt(3/5*3*c/(5*d))*1.2**2.5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2; c=sweep/surrogate_curve_N3.txt#line:h_min/H!last; d=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |
| 5 | 1.12 <!-- src: =a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)); a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> | 1.12 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*5/5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> | 1.12 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*5*c/(5*d); a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last; d=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 0.712 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*1*1.2**-2.5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 -->–1.77 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*1*1.2**2.5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> |
| 7 | 1.12 <!-- src: =a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)); a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> | 1.57 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*7/5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2 --> | 0.859 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*7*c/(5*d); a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2; c=sweep/surrogate_curve_N7.txt#line:h_min/H!last; d=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> | 0.737 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*sqrt(7/5*7*c/(5*d))*1.2**-2.5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2; c=sweep/surrogate_curve_N7.txt#line:h_min/H!last; d=sweep/surrogate_curve_N5.txt#line:h_min/H!last -->–1.83 <!-- src: =(a*(b/a)**(log(1/(0.4*sqrt(2)))/log(8)))*sqrt(7/5*7*c/(5*d))*1.2**2.5; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2; b=logs/fold/figs/drop_fold.txt#line:gamma 1.0000 N 5!pick=2; c=sweep/surrogate_curve_N7.txt#line:h_min/H!last; d=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |

The same reading as the drop: a hypothesis is kept if the measured shift is within ×1.2 of its r(N).

**The result.** All 18 cells reached T.

<!-- results: labels=1 -->
| N | ξ* | bracket | shift | worst at the top rung |
|---|---|---|---|---|
| 3 | 1.15 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=2 --> | 1.13 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=3 -->–1.36 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=4 --> | 1.035 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=5 --> | 8.2e-07 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p6315_g0p12500!pick=7 --> |
| 5 | 1.11 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=2 --> | 1.03 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=3 -->–1.23 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=4 --> | 1.000 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=5 --> | 2.1e-08 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p7727_g0p12500!pick=7 --> |
| 7 | 1.13 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=2 --> | 1.06 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=3 -->–1.27 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=4 --> | 1.020 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=5 --> | 5.3e-10 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p8337_g0p12500!pick=7 --> |

![worst against ξ, a curve per N](figs/zalesak_fold.png)

- **The edge folds on ξ.** The shifts are 1.035 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=5 --> and 1.020 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=5 -->, inside one ladder step. The ε/H and
  $\varepsilon/h_{\mathrm{GLL,min}}$ predictions miss by ×1.33<!-- src: =a/b; a=logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=5; b=logs/fold/figs/zalesak_fold.txt#line:hypothesis eps/hmin!last -->–1.72<!-- src: =a/0.6; a=logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=5 -->.
- **The level was predicted:** ξ*(5) is 1.11 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=2 -->, against the anchor 1.12 from the drop's edges at the disk's
  fastest point.
- **Above the edge the worst falls with N, to a floor.** The slot corners may set it: a hypothesis, not tested. At the top rung it is
  8.2e-7 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p6315_g0p12500!pick=7 -->, 2.1e-8 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p7727_g0p12500!pick=7 --> and
  5.3e-10 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p8337_g0p12500!pick=7 --> at N = 3, 5, 7; at N = 3 it rises with ξ above the edge and stays
  within ×1.3 of the threshold. So the whole-curve fit does not apply here (rms 1.2 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=7 --> and 1.8 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=7 --> decades);
  the edge crossing does.
- **Cost on egidius:** 85 <!-- src: logs/fold/Z3/timing.txt#line:zalesak_x0p6557_g0p12500!last -->–94 <!-- src: logs/fold/Z3/timing.txt#line:zalesak_x1p6315_g0p12500!last --> s per cell at N = 3,
  608 <!-- src: logs/fold/Z5/timing.txt#line:zalesak_x0p7124_g0p12500!last -->–991 <!-- src: logs/fold/Z5/timing.txt#line:zalesak_x1p7727_g0p12500!last --> s at N = 5,
  2810 <!-- src: logs/fold/Z7/timing.txt#line:zalesak_x1p8337_g0p12500!last -->–3729 <!-- src: logs/fold/Z7/timing.txt#line:zalesak_x1p0612_g0p12500!last --> s at N = 7.

### Boundedness and shape together

At the smallest ξ of each ladder that is bounded (worst ≤ 1e-6 there and above). The last column is over the whole
ladder: the geometric-mean ratio of $d_{mean}$ to N = 5's at equal ξ.

<!-- results: labels=3 -->
| case | γ/u_max | N | ξ | worst | $E_s$ | $d_{mean}/H$ | $d_{mean}$ over N = 5, equal ξ |
|---|---|---|---|---|---|---|---|
| drop | 1/8 | 3 | 1.51 <!-- src: logs/fold/N3/results.csv#line:drop_x1p5056_g0p12500,!pick=2 --> | 6.1e-9 <!-- src: logs/fold/N3/results.csv#line:drop_x1p5056_g0p12500,!pick=7 --> | 0 <!-- src: logs/fold/N3/results.csv#line:drop_x1p5056_g0p12500,!pick=5 --> | 9.3e-4 <!-- src: logs/fold/N3/results.csv#line:drop_x1p5056_g0p12500,!pick=9 --> | 8 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 0.1250 N 3!last --> |
| drop | 1/8 | 5 | 1.36 <!-- src: logs/fold/N5/results.csv#line:drop_x1p3633_g0p12500,!pick=2 --> | 9.8e-8 <!-- src: logs/fold/N5/results.csv#line:drop_x1p3633_g0p12500,!pick=7 --> | 1.4e-4 <!-- src: logs/fold/N5/results.csv#line:drop_x1p3633_g0p12500,!pick=5 --> | 1.7e-4 <!-- src: logs/fold/N5/results.csv#line:drop_x1p3633_g0p12500,!pick=9 --> | — |
| drop | 1/8 | 7 | 1.41 <!-- src: logs/fold/N7/results.csv#line:drop_x1p4102_g0p12500,!pick=2 --> | 1.6e-8 <!-- src: logs/fold/N7/results.csv#line:drop_x1p4102_g0p12500,!pick=7 --> | 0 <!-- src: logs/fold/N7/results.csv#line:drop_x1p4102_g0p12500,!pick=5 --> | 5.2e-5 <!-- src: logs/fold/N7/results.csv#line:drop_x1p4102_g0p12500,!pick=9 --> | 0.33 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 0.1250 N 7!last --> |
| drop | 1 | 3 | 0.88 <!-- src: logs/fold/N3/results.csv#line:drop_x0p8802_g1p00000,!pick=2 --> | 3.5e-13 <!-- src: logs/fold/N3/results.csv#line:drop_x0p8802_g1p00000,!pick=7 --> | 0 <!-- src: logs/fold/N3/results.csv#line:drop_x0p8802_g1p00000,!pick=5 --> | 1.9e-3 <!-- src: logs/fold/N3/results.csv#line:drop_x0p8802_g1p00000,!pick=9 --> | 3.5 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 1.0000 N 3!last --> |
| drop | 1 | 5 | 0.96 <!-- src: logs/fold/N5/results.csv#line:drop_x0p9564_g1p00000,!pick=2 --> | 3.8e-13 <!-- src: logs/fold/N5/results.csv#line:drop_x0p9564_g1p00000,!pick=7 --> | 2.7e-4 <!-- src: logs/fold/N5/results.csv#line:drop_x0p9564_g1p00000,!pick=5 --> | 4.3e-4 <!-- src: logs/fold/N5/results.csv#line:drop_x0p9564_g1p00000,!pick=9 --> | — |
| drop | 1 | 7 | 0.99 <!-- src: logs/fold/N7/results.csv#line:drop_x0p9893_g1p00000,!pick=2 --> | 6.9e-13 <!-- src: logs/fold/N7/results.csv#line:drop_x0p9893_g1p00000,!pick=7 --> | 0 <!-- src: logs/fold/N7/results.csv#line:drop_x0p9893_g1p00000,!pick=5 --> | 1.9e-4 <!-- src: logs/fold/N7/results.csv#line:drop_x0p9893_g1p00000,!pick=9 --> | 0.5 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 1.0000 N 7!last --> |
| zalesak | 1/8 | 3 | 1.36 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p3596_g0p12500,!pick=2 --> | 3.7e-7 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p3596_g0p12500,!pick=7 --> | 1.4e-2 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p3596_g0p12500,!pick=5 --> | 3.4e-2 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p3596_g0p12500,!pick=9 --> | 5.3 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d_mean gamma 0.1250 N 3!last --> |
| zalesak | 1/8 | 5 | 1.23 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p2311_g0p12500,!pick=2 --> | 1.0e-9 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p2311_g0p12500,!pick=7 --> | 9.2e-5 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p2311_g0p12500,!pick=5 --> | 6.0e-3 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p2311_g0p12500,!pick=9 --> | — |
| zalesak | 1/8 | 7 | 1.27 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p2734_g0p12500,!pick=2 --> | 1.0e-11 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p2734_g0p12500,!pick=7 --> | 2.7e-5 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p2734_g0p12500,!pick=5 --> | 2.6e-3 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p2734_g0p12500,!pick=9 --> | 0.43 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d_mean gamma 0.1250 N 7!last --> |

![drop: shape error against ξ](figs/drop_shape.png)

![Zalesak: shape error against ξ](figs/zalesak_shape.png)

- **The size of the error does not line up on ξ.** At a ξ that bounds every N, it still falls with N.
- **Zalesak: $E_s$ and $d_{mean}$ show the same trends.** Both fall with N at every ξ, and neither falls with ξ above
  the edge. So the smallest bounded ξ has the best shape of the bounded cells.
- **Drop: $E_s$ cannot compare the N.** It is 0 in every N = 3 cell, where $d_{mean}$ is largest: no GLL node lies
  between the two curves. At N = 5 it stays at 1.4e-4 <!-- src: logs/fold/N5/results.csv#line:drop_x2p3558_g0p12500,!pick=5 --> while $d_{mean}$ falls to 1.8e-5 <!-- src: logs/fold/N5/results.csv#line:drop_x2p3558_g0p12500,!pick=9 --> H.
- **Drop: $d_{mean}$ falls with ξ and with N.**
- **Why the two differ:** to first order the area between the curves is the perimeter times $d_{mean}$, which would make
  $E_s\approx d_{mean}/(2A)$, A the exact area. $E_s$ samples that area at the GLL nodes, so its size is not reliable
  when the curves are much closer than the node spacing.

**The form of the error against ξ.** A shift along ξ cannot see curves that differ by a constant factor, so here each N
gets its own height (`heatmap.py level`):

![Zalesak: E_r against ξ, raw and relative](figs/zalesak_level.png)

![drop: E_r against ξ, raw and relative](figs/drop_level.png)

Zalesak, γ/u_max 1/8: $E_r$ above its own ladder minimum, in %.

<!-- results: labels=1 -->
| N | ξ of the minimum | at ξ 1.0 | 1.1 | 1.2 | 1.3 |
|---|---|---|---|---|---|
| 3 | 0.66 <!-- src: logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 3 !pick=6 --> | 8 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 3 !pick=2 --> | 12 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 3 !pick=3 --> | 16 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 3 !pick=4 --> | 19 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 3 !pick=5 --> |
| 5 | 0.85 <!-- src: logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 5 !pick=6 --> | 3 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 5 !pick=2 --> | 10 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 5 !pick=3 --> | 19 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 5 !pick=4 --> | 27 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 5 !pick=5 --> |
| 7 | 1.06 <!-- src: logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 7 !pick=6 --> | 0 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 7 !pick=2 --> | 3 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 7 !pick=3 --> | 12 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 7 !pick=4 --> | 21 <!-- src: =100*(a-1); a=logs/fold/figs/zalesak_level.txt#line:over_min E_r gamma 0.1250 N 7 !pick=5 --> |

- **Zalesak: one curve times a factor per N, up to ξ ≈ 1.3.** Above that N = 7 rises faster. With one height per N, the
  N = 5 and 7 curves differ by 0.012 <!-- src: logs/fold/figs/zalesak_level.txt#line:spread E_r gamma 0.1250 N 5,7 on xi:!pick=3 --> decades rms on ξ, 0.040 <!-- src: logs/fold/figs/zalesak_level.txt#line:spread E_r gamma 0.1250 N 5,7 on eps/H:!pick=3 --> on ε/H and 0.035 <!-- src: logs/fold/figs/zalesak_level.txt#line:spread E_r gamma 0.1250 N 5,7 on eps/hmin:!pick=3 --> on
  $\varepsilon/h_{\mathrm{GLL,min}}$. For $d_{mean}$, ξ (0.016 <!-- src: logs/fold/figs/zalesak_level.txt#line:spread d_mean gamma 0.1250 N 5,7 on xi:!pick=3 -->) and $\varepsilon/h_{\mathrm{GLL,min}}$ (0.015 <!-- src: logs/fold/figs/zalesak_level.txt#line:spread d_mean gamma 0.1250 N 5,7 on eps/hmin:!pick=3 -->) tie.
- **Drop: ξ is not the best axis for the error, and there is no best ξ.** $E_r$ falls all the way up the ladder. With one
  height per N, N = 5 and 7 differ by 0.070 <!-- src: logs/fold/figs/drop_level.txt#line:spread E_r gamma 0.1250 N 5,7 on xi:!pick=3 --> decades on ξ against 0.032 <!-- src: logs/fold/figs/drop_level.txt#line:spread E_r gamma 0.1250 N 5,7 on eps/hmin:!pick=3 --> on $\varepsilon/h_{\mathrm{GLL,min}}$ at γ/u_max 1/8, and
  0.031 <!-- src: logs/fold/figs/drop_level.txt#line:spread E_r gamma 1.0000 N 5,7 on xi:!pick=3 --> against 0.008 <!-- src: logs/fold/figs/drop_level.txt#line:spread E_r gamma 1.0000 N 5,7 on eps/hmin:!pick=3 --> at 1. So on the drop, shape is no reason to go to a low ξ.
- **$E_s$ gives a different best ξ from $E_r$.** On Zalesak it is smallest at the lowest rung for every N, where φ is unbounded;
  at ξ = 1.0 it is 1.4 <!-- src: logs/fold/figs/zalesak_level.txt#line:over_min E_s gamma 0.1250 N 3 !pick=2 -->, 2.1 <!-- src: logs/fold/figs/zalesak_level.txt#line:over_min E_s gamma 0.1250 N 5 !pick=2 --> and 2.1 <!-- src: logs/fold/figs/zalesak_level.txt#line:over_min E_s gamma 0.1250 N 7 !pick=2 --> times that at N = 3, 5, 7.
- **$E_{sharp}$, the error against the sharp shape, measures ε and nothing else here.** A tanh profile on the exact shape has
  $E_{sharp}=2\ln2\,\varepsilon P/A$: 11.09 ε on the drop, 34.24 ε on Zalesak (P the perimeter, A the area). The ladders give 11.09 <!-- src: =a*250/2.3558; a=logs/fold/N5/results.csv#line:drop_x2p3558_g0p12500!last -->–11.28 <!-- src: =a*150/0.5094; a=logs/fold/N3/results.csv#line:drop_x0p5094_g1p00000!last --> ε and
  32.41 <!-- src: =a*150/1.6315; a=logs/fold/Z3/results.csv#line:zalesak_x1p6315_g0p12500!last -->–34.13 <!-- src: =a*150/0.6557; a=logs/fold/Z3/results.csv#line:zalesak_x0p6557_g0p12500!last --> ε. So by this measure the thinnest bounded interface is best in both cases, but by construction: it says
  nothing about how well the shape is transported. On the drop $E_r$ and $d_{mean}$ say the opposite.
- **On the curve, $E_{sharp}\propto\xi H/N$:** it depends on the node count, not on N by itself.
- With N = 3 included, the shared range on ε/H and $\varepsilon/h_{\mathrm{GLL,min}}$ is only ×1.2, too short to compare the axes.

### What the rule does not cover

- **Other γ/u_max.** The ladders here ran Zalesak at 1/8 only, the drop at 1/8 and 1. The surrogate's 1e-6 edge moves up as γ falls: at 1/32 and
  N = 5 the worst is still 3.4e-6 <!-- src: sweep/surrogate_map_N5.txt#line:eps/H 0.4451!pick=1 --> at ξ 2.2. The other γ/u_max: § The grids on Arrhenius.
- **Zalesak at H = 1/100:** its 1e-6 edge is a little higher there, partly for a known reason (§ Three checks on egidius, 3).
- **N = 3's best shape on Zalesak:** its $E_r$ minimum is at the ladder's lowest rung, so it may lie lower.
- **Straining flow.** On the drop, the first 5 % of the run sets the 1e-6 edge to within 1 % <!-- src: =100*(1-a); a=logs/fold/figs/drop_early5.txt#line:edge 1e-06 gamma 0.1250 N 3!pick=5 --> and
  the 1e-12 edge to within 2 % <!-- src: =100*(1-a); a=logs/fold/figs/drop_early5.txt#line:edge 1e-12 gamma 1.0000 N 7!pick=5 --> (`../logs/fold/figs/drop_early5.txt`), so it
  says little about a flow that keeps straining the interface. There the edge is about 1.5 times higher: Rider–Kothe,
  § Three checks on egidius.

## The grids on Arrhenius

The edge ladders and the full grids at H = 1/50 (steps 1 and 3 of § The grid). The smallest ξ from which the worst overshoot stays at or below the level:

<!-- results: labels=1 -->
| γ/u_max | drop 1e-6: N = 3 | 5 | 7 | drop 1e-12: N = 3 | 5 | 7 | Zalesak 1e-6: N = 5 | 7 |
|---|---|---|---|---|---|---|---|---|
| 1/32 | 2.30 <!-- src: logs/arrhenius_edges.txt#line:edge6 drop N 3 gamma 0.0312!pick=2 --> | 2.11 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.0312 N 5!pick=2 --> | 1.94 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.0312 N 7!pick=2 --> | 2.89 <!-- src: logs/arrhenius_edges.txt#line:edge12 drop N 3 gamma 0.0312!pick=2 --> | 2.69 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.0312 N 5!pick=2 --> | 2.84 <!-- src: logs/arrhenius_edges.txt#line:edge12 drop N 7 gamma 0.0312!pick=2 --> | open | 1.79 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.0312!pick=2 --> |
| 1/16 | 1.79 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.0625 N 3!pick=2 --> | 1.61 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.0625 N 5!pick=2 --> | 1.58 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.0625 N 7!pick=2 --> | 1.94 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.0625 N 3!pick=2 --> | 2.13 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.0625 N 5!pick=2 --> | 2.12 <!-- src: logs/arrhenius_edges.txt#line:edge12 drop N 7 gamma 0.0625!pick=2 --> | 1.35 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 0.0625!pick=2 --> | 1.43 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.0625!pick=2 --> |
| 1/8 | 1.39 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.1250 N 3!pick=2 --> | 1.30 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.1250 N 5!pick=2 --> | 1.27 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.1250 N 7!pick=2 --> | 1.64 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.1250 N 3!pick=2 --> | 1.60 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.1250 N 5!pick=2 --> | 1.59 <!-- src: logs/arrhenius_edges.txt#line:edge12 drop N 7 gamma 0.1250!pick=2 --> | 1.13 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 0.1250!pick=2 --> | 1.29 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.1250!pick=2 --> |
| 1/4 | 1.10 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.2500 N 3!pick=2 --> | 1.08 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.2500 N 5!pick=2 --> | 1.10 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.2500 N 7!pick=2 --> | 1.26 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.2500 N 3!pick=2 --> | 1.28 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.2500 N 5!pick=2 --> | 1.47 <!-- src: logs/arrhenius_edges.txt#line:edge12 drop N 7 gamma 0.2500!pick=2 --> | 0.94 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 0.2500!pick=2 --> | 1.13 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.2500!pick=2 --> |
| 1/2 | 0.89 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.5000 N 3!pick=2 --> | 0.91 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.5000 N 5!pick=2 --> | 0.92 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 0.5000 N 7!pick=2 --> | 1.02 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.5000 N 3!pick=2 --> | 1.04 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 0.5000 N 5!pick=2 --> | 1.18 <!-- src: logs/arrhenius_edges.txt#line:edge12 drop N 7 gamma 0.5000!pick=2 --> | 0.94 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 0.5000!pick=2 --> | 1.14 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.5000!pick=2 --> |
| 1 | 0.79 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 1.0000 N 3!pick=2 --> | 0.82 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 1.0000 N 5!pick=2 --> | 0.88 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 1.0000 N 7!pick=2 --> | 0.85 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 1.0000 N 3!pick=2 --> | 0.89 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 1.0000 N 5!pick=2 --> | 1.12 <!-- src: logs/arrhenius_edges.txt#line:edge12 drop N 7 gamma 1.0000!pick=2 --> | 1.01 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 1.0000!pick=2 --> | 1.20 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 1.0000!pick=2 --> |
| 2 | 0.72 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 2.0000 N 3!pick=2 --> | 0.74 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 2.0000 N 5!pick=2 --> | 0.85 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 2.0000 N 7!pick=2 --> | 0.76 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 2.0000 N 3!pick=2 --> | 0.79 <!-- src: logs/arrhenius/figs/edges_collapse.txt#line:edge12 drop gamma 2.0000 N 5!pick=2 --> | 0.95 <!-- src: logs/arrhenius_edges.txt#line:edge12 drop N 7 gamma 2.0000!pick=2 --> | 1.02 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 2.0000!pick=2 --> | 1.23 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 2.0000!pick=2 --> |

- **Drop:** from the edge ladders. From the full grid, whose rungs are ×1.35 apart: N = 3 at γ/u_max 1/32, where the first 5 % of T is not
  enough, and N = 7's 1e-12 edges. **Do not use the 1e-12 edges of `edge_N7` at γ/u_max ≥ 1/8:** those short runs level off
  at 1e-12 to 2e-12, the full-length cells do not. The cause is not known.
- **Zalesak:** from the full grid and, at N = 5 and 7, the finer rungs near the edge (`../logs/arrhenius/zalesak_edge_N{5,7}/`; edges in `../logs/arrhenius/zedges.txt`, with the full grid's alone beside them). "Open": the cells that miss the level are ones the domain edge can affect (next section).
- **Zalesak's N = 7 edge lies above N = 5's** by ×1.06 <!-- src: =a/b; a=logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.0625!pick=2; b=logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 0.0625!pick=2 --> at γ/u_max 1/16 and ×1.13 <!-- src: =a/b; a=logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.1250!pick=2; b=logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 0.1250!pick=2 -->–1.21 <!-- src: =a/b; a=logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.5000!pick=2; b=logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 0.5000!pick=2 --> from 1/8 up. The drop's 1e-6 edges stay closer. At γ/u_max 1/4 and 1/2 N = 7 is not bounded at ξ 1.1085 (1.3e-4 <!-- src: logs/arrhenius/zalesak_edge_N7/results.csv#line:zalesak_x1p1085_g0p25000,0,!pick=7 -->, 2.5e-4 <!-- src: logs/arrhenius/zalesak_edge_N7/results.csv#line:zalesak_x1p1085_g0p50000,0,!pick=7 -->) where N = 5 is at 1.3e-11 <!-- src: logs/arrhenius/zalesak_edge_N5/results.csv#line:zalesak_x1p1085_g0p25000,0,!pick=7 -->; leaving out t < 0.05 does not change that (`../logs/arrhenius/zstart/an-7300030.out`). Without the finer rungs these edges read 1.00 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.2500!pick=5 --> and 0.99 <!-- src: logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 0.5000!pick=5 --> (`zedges.txt`, coarse).
- **Diverged:** 1 <!-- src: logs/arrhenius_edges.txt#line:cells N 3!pick=3 -->, 6 <!-- src: logs/arrhenius_edges.txt#line:cells N 5!pick=3 --> and 7 <!-- src: logs/arrhenius_edges.txt#line:cells N 7!pick=3 --> of 112 cells at N = 3, 5, 7, all below the 1e-6 edge.
- At N = 5 and 7 and γ/u_max 1 and 2 a short start transient (t = 0.018 at N = 7) sets Zalesak's edge. It comes from the sharp start shape (`../zalesak_disk/README.md` § The start-up overshoot; the rounded start was tested at N = 5 only).
- **Rechecked with the every-step log** (`../logs/arrhenius/edge_recheck/`). An edge cell is the lowest bounded rung of a column, in the full grids and the finer Zalesak rungs. All 39 <!-- src: logs/arrhenius/edge_recheck/RESULTS.txt#line:Edges that move!pick=0 --> edge cells stay ≤ 1e-6, the highest at 8.96e-7 <!-- src: logs/arrhenius/edge_recheck/compare.csv#line:edge,zalesak,5,0.0625,1.3528!pick=4 -->. Their frames are byte-for-byte the same as before. So no edge cell moves. The drop edges taken from the ladders were not rechecked.

**Above its edge, Zalesak's overshoot grows with ε and stays below φ's tail at the domain edge,** $e^{-0.1/\varepsilon}$, at every N (γ/u_max 1/8;
N = 7 at ξ 1.22 is still below its edge):

<!-- results: labels=2 -->
| N | ξ | tail | worst |
|---|---|---|---|
| 3 | 1.2245 | 5e-6 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 3 gamma 0.1250 xi 1.2245!pick=4 --> | 4.4e-7 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 3 gamma 0.1250 xi 1.2245!pick=5 --> |
| 3 | 1.6510 | 1e-4 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 3 gamma 0.1250 xi 1.6510!pick=4 --> | 8.3e-7 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 3 gamma 0.1250 xi 1.6510!pick=5 --> |
| 3 | 2.2255 | 1e-3 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 3 gamma 0.1250 xi 2.2255!pick=4 --> | 8.0e-7 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 3 gamma 0.1250 xi 2.2255!pick=5 --> |
| 3 | 3.0000 | 7e-3 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 3 gamma 0.1250 xi 3.0000!pick=4 --> | 3.1e-6 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 3 gamma 0.1250 xi 3.0000!pick=5 --> |
| 5 | 1.2245 | 1e-9 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 5 gamma 0.1250 xi 1.2245!pick=4 --> | 8.9e-10 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 5 gamma 0.1250 xi 1.2245!pick=5 --> |
| 5 | 1.6510 | 3e-7 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 5 gamma 0.1250 xi 1.6510!pick=4 --> | 1.1e-8 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 5 gamma 0.1250 xi 1.6510!pick=5 --> |
| 5 | 2.2255 | 1e-5 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 5 gamma 0.1250 xi 2.2255!pick=4 --> | 7.2e-8 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 5 gamma 0.1250 xi 2.2255!pick=5 --> |
| 5 | 3.0000 | 2e-4 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 5 gamma 0.1250 xi 3.0000!pick=4 --> | 5.1e-7 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 5 gamma 0.1250 xi 3.0000!pick=5 --> |
| 7 | 1.2245 | 4e-13 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 1.2245!pick=4 --> | 6.5e-6 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 1.2245!pick=5 --> |
| 7 | 1.6510 | 6e-10 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 1.6510!pick=4 --> | 5.9e-11 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 1.6510!pick=5 --> |
| 7 | 2.2255 | 1e-7 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 2.2255!pick=4 --> | 2.8e-9 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 2.2255!pick=5 --> |
| 7 | 3.0000 | 9e-6 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 3.0000!pick=4 --> | 3.8e-8 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 3.0000!pick=5 --> |

- The worst column comes from the every-100-steps log. The re-check covered five rows: N = 3 at ξ 1.2245, 1.6510 and 2.2255, N = 5 at 1.2245 and N = 7 at 1.6510. The N = 5 and 7 rows stay; the every-step log raises the N = 3 rows at ξ 1.2245, 1.6510 and 2.2255 to 5.4e-7 <!-- src: logs/arrhenius/edge_recheck/compare.csv#line:edge,zalesak,3,0.125,1.2245!pick=4 -->, 8.5e-7 <!-- src: logs/arrhenius/edge_recheck/compare.csv#line:next,zalesak,3,0.125,1.651!pick=4 --> and 4.6e-6 <!-- src: logs/arrhenius/edge_recheck/compare.csv#line:next,zalesak,3,0.125,2.2255!pick=4 -->. The last is a start spike at t = 0.0059 <!-- src: logs/arrhenius/edge_recheck/compare.csv#line:next,zalesak,3,0.125,2.2255!pick=6 -->, so that cell is no longer bounded. All three stay below the tail.

## Three checks on egidius

The drop at two other H, and Rider–Kothe, which strains the interface. N = 5, γ/u_max 1/8 and 1, every run at full length.
Predictions, written before the runs: `../logs/transfer/PREREGISTERED.txt` (local).

**1. Another H: the 1e-6 edge does not move.** The drop, the six ξ of the H = 1/50 ladders per γ, 12 cells per H.

<!-- results: labels=2 -->
| γ/u_max | edge | H = 1/25 | 1/50 | 1/100 |
|---|---|---|---|---|
| 1/8 | 1e-6 | 1.27 <!-- src: logs/transfer/results.txt#line:edge6 drop_h25 gamma 0.125!pick=1 --> | 1.27 <!-- src: logs/transfer/results.txt#line:edge6 drop_h50 gamma 0.125!pick=1 --> | 1.27 <!-- src: logs/transfer/results.txt#line:edge6 drop_h100 gamma 0.125!pick=1 --> |
| 1 | 1e-6 | 0.81 <!-- src: logs/transfer/results.txt#line:edge6 drop_h25 gamma 1.000!pick=1 --> | 0.81 <!-- src: logs/transfer/results.txt#line:edge6 drop_h50 gamma 1.000!pick=1 --> | 0.81 <!-- src: logs/transfer/results.txt#line:edge6 drop_h100 gamma 1.000!pick=1 --> |
| 1 | 1e-3 | 0.68 <!-- src: logs/transfer/results.txt#line:edge3 drop_h25 gamma 1.000!pick=1 --> | 0.68 <!-- src: logs/transfer/results.txt#line:edge3 drop_h50 gamma 1.000!pick=1 --> | 0.68 <!-- src: logs/transfer/results.txt#line:edge3 drop_h100 gamma 1.000!pick=1 --> |
| 1 | 1e-12 | 0.91 <!-- src: logs/transfer/results.txt#line:edge12 drop_h25 gamma 1.000!pick=1 --> | 0.95 <!-- src: logs/transfer/results.txt#line:edge12 drop_h50 gamma 1.000!pick=1 --> | 1.06 <!-- src: logs/transfer/results.txt#line:edge12 drop_h100 gamma 1.000!pick=1 --> |

- So the edge follows ξ, not an absolute ε, on the drop.
- **One cell blew up:** H = 1/100, γ/u_max 1, ξ 0.5535, below every edge. Its worst stays below 1e-2, as at H = 1/25 and 1/50, until
  t ≈ 0.7, then grows until φ's solver diverges at t = 0.87 <!-- src: logs/transfer/results.txt#line:cell drop_h100 gamma 1.000 xi 0.5535!pick=3 -->.
- **The cause: compression where ψ is flat.** Beyond 25ε from the interface ψ is constant up to small noise from its transport. The normal
  $\nabla\psi/\max(|\nabla\psi|,10^{-6})$ has full length at about half of those nodes, in random directions, and the compression then grows φ
  there. The blow-up starts 0.12 outside the drop; φ is the same on every z-layer to 2e-6, so it is not the slab's z-mode. In a
  test copy with the compression faded out between |ψ| = 20ε and 22ε the run reaches T, its worst stays at 7e-3, and φ in the flat
  region stays below 4e-6 (`../logs/transfer/diag/`, local). The code here does not have that change (`TODOs.md`, 0.94).
- **H = 1/50 at the same ξ was on its way too:** φ in the flat region had reached 5.8e-3 at T; 1.3e-6 in the test copy.
- **The 1e-6 edge is not affected:** at and above it φ in the flat region is off by about 1e-9 at most in these runs. Below it, at γ/u_max ≥ 1, the
  worst can depend on the length of the run.
- **At γ/u_max 1 the smallest overshoots grow during the run at H = 1/100:** at ξ 0.9564 from 2e-13 in the first quarter to 7.7e-12 <!-- src: logs/transfer/results.txt#line:cell drop_h100 gamma 1.000 xi 0.9564!pick=2 --> in
  the last (at H = 1/50 to 3.8e-13 <!-- src: logs/transfer/results.txt#line:cell drop_h50 gamma 1.000 xi 0.9564!pick=2 -->). That raises the 1e-12 edge. Its largest error is in the flat region inside the drop,
  so compression in the flat ψ may cause it; a slow drift seen in short N = 7 runs on Arrhenius is another candidate. Not tested.
- **So 5 % of T is not enough to rule out late growth at γ/u_max ≥ 1 on a fine mesh.** At 1/8, the value of § The H check, no cell grew.

**2. Strain: the edge moves up.** Rider–Kothe, H = 1/64, T = 8, six ξ ×1.25 apart, φ tolerance 1e-12.

<!-- results: labels=1 -->
| ξ | γ/u_max 1/8: worst | $E_r$ | $E_s$ | γ/u_max 1: worst | $E_r$ | $E_s$ |
|---|---|---|---|---|---|---|
| 1.00 | 7.5e-3 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 0.125 xi 1.0000!pick=2 --> | 0.020 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 1.0000!pick=2 --> | 0.0092 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 1.0000!pick=3 --> | 1.7e-3 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 1.000 xi 1.0000!pick=2 --> | 0.039 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 1.0000!pick=2 --> | 0.0186 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 1.0000!pick=3 --> |
| 1.25 | 8.2e-5 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 0.125 xi 1.2500!pick=2 --> | 0.029 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 1.2500!pick=2 --> | 0.0101 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 1.2500!pick=3 --> | 4.6e-5 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 1.000 xi 1.2500!pick=2 --> | 0.041 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 1.2500!pick=2 --> | 0.0190 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 1.2500!pick=3 --> |
| 1.56 | 1.4e-5 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 0.125 xi 1.5625!pick=2 --> | 0.041 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 1.5625!pick=2 --> | 0.0118 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 1.5625!pick=3 --> | 9.8e-12 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 1.000 xi 1.5625!pick=2 --> | 0.050 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 1.5625!pick=2 --> | 0.0243 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 1.5625!pick=3 --> |
| 1.95 | 5.4e-6 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 0.125 xi 1.9531!pick=2 --> | 0.074 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 1.9531!pick=2 --> | 0.0204 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 1.9531!pick=3 --> | 4.1e-11 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 1.000 xi 1.9531!pick=2 --> | 0.054 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 1.9531!pick=2 --> | 0.0245 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 1.9531!pick=3 --> |
| 2.44 | 3.1e-7 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 0.125 xi 2.4414!pick=2 --> | 0.115 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 2.4414!pick=2 --> | 0.0272 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 2.4414!pick=3 --> | 9.8e-10 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 1.000 xi 2.4414!pick=2 --> | 0.079 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 2.4414!pick=2 --> | 0.0314 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 2.4414!pick=3 --> |
| 3.05 | 5.7e-8 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 0.125 xi 3.0518!pick=2 --> | 0.170 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 3.0518!pick=2 --> | 0.0392 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 0.125 xi 3.0518!pick=3 --> | 3.6e-9 <!-- src: logs/transfer/results.txt#line:cell rk_h64 gamma 1.000 xi 3.0518!pick=2 --> | 0.099 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 3.0518!pick=2 --> | 0.0362 <!-- src: logs/transfer/results.txt#line:err rk_h64 gamma 1.000 xi 3.0518!pick=3 --> |

- **The 1e-6 edge is at ξ 2.23 <!-- src: logs/transfer/results.txt#line:edge6 rk_h64 gamma 0.125!pick=1 --> for γ/u_max 1/8 and 1.32 <!-- src: logs/transfer/results.txt#line:edge6 rk_h64 gamma 1.000!pick=1 --> for 1,** about 1.5 times the 1D curve. The rule from the
  curve does not carry over to this flow, at either γ; the prediction said so for γ/u_max 1.
- **A bounded ξ exists,** at both γ. The 1e-3 edges are at 1.10 <!-- src: logs/transfer/results.txt#line:edge3 rk_h64 gamma 0.125!pick=1 --> and 1.03 <!-- src: logs/transfer/results.txt#line:edge3 rk_h64 gamma 1.000!pick=1 -->.
- **The shape gets worse as ξ grows,** so the thinnest bounded interface is also the best bounded one here.
- Strain is not separated from the re-initialization events. At ξ 1 the overshoot is there before the first event (t = 0.5).
- The cell ξ 3.05, γ/u_max 1/8 varies across the one-element-thick slab by 0.04; do not use its errors.
- One H and one N. Other N: § Rider–Kothe at other N.

**3. Zalesak at large ε: the edge of the domain.** On Arrhenius the H check's Zalesak cells at H = 1/25 did not reach 1e-6 up to ξ 1.48, so
that check failed as written. The cause is the box, not the scheme: the disk passes 0.1 from the periodic edge once per quarter turn, φ there is still
about $e^{-0.1/\varepsilon}$, and the rotation is not periodic across that edge. The same cells in the box $[-0.2,1.2]^2$, with the same elements, Δt, ε
and γ (the `gamma` key divided by 1.4, since u_max is measured at the corners):

<!-- results: labels=3 -->
| N | H | ξ | worst, unit square | worst, larger box |
|---|---|---|---|---|
| 5 | 1/25 | 1.03 | 3.8e-5 <!-- src: logs/transfer/diag/zal_box.txt#line:unit_h25_x1p0259!pick=1 --> | 2.8e-5 <!-- src: logs/transfer/diag/zal_box.txt#line:big_h25_x1p0259!pick=1 --> |
| 5 | 1/25 | 1.23 | 6.5e-5 <!-- src: logs/transfer/diag/zal_box.txt#line:unit_h25_x1p2311!pick=1 --> | 1.4e-8 <!-- src: logs/transfer/diag/zal_box.txt#line:big_h25_x1p2311!pick=1 --> |
| 5 | 1/25 | 1.48 | 9.7e-5 <!-- src: logs/transfer/diag/zal_box.txt#line:unit_h25_x1p4773!pick=1 --> | 2.6e-13 <!-- src: logs/transfer/diag/zal_box.txt#line:big_h25_x1p4773!pick=1 --> |
| 3 | 1/50 | 3.00 | 3.1e-6 <!-- src: logs/transfer/diag/zal_box.txt#line:unit_n3_x3!pick=1 --> | 1.5e-10 <!-- src: logs/transfer/diag/zal_box.txt#line:big_n3_x3!pick=1 --> |
| 7 | 1/50 | 1.65 | 5.9e-11 <!-- src: logs/arrhenius_edges.txt#line:worst zalesak N 7 gamma 0.1250 xi 1.6510!pick=5 --> | 2.3e-16 <!-- src: logs/transfer/diag/zal_box.txt#line:big_n7_x1p6510!pick=1 --> |

- **In the larger box the 1e-6 edge at H = 1/25 is ξ 1.11 <!-- src: logs/transfer/diag/zal_box.txt#line:edge6 big_h25!pick=0 -->,** the same as at H = 1/50.
- **On the unit square, a cell can miss a level because of the domain edge once $e^{-0.1/\varepsilon}$ is above that level:** ε above about 0.007 for
  1e-6, above about 0.0036 for 1e-12. The N = 7 cell (ε 0.0047) misses 1e-12 on the unit square only. A cell that meets a level there is fine.
- N = 3's and N = 7's rise at large ξ were each tested at one cell, γ/u_max 1/8.
- At H = 1/100 Zalesak's 1e-6 edge is 1.26 (Arrhenius), inside its range but above 1.11. The worst comes in the first steps, at the slot-top corners; leaving out t < 0.05 moves the edge only to 1.23 <!-- src: logs/arrhenius/zstart/an-7300030.out#line:N 5 H 1/100 gamma 0.125!pick=6 -->, so the rest of the gap is open (`../zalesak_disk/README.md` § The start-up overshoot).

## Rider–Kothe at other N

Does the edge under strain also follow ξ? Rider–Kothe at N = 3 and 7, H = 1/64, full length, γ/u_max 1/8 and 1, six ξ ×1.2 apart
(`gen_sweep.py ladder <root> --N n --case rk`, 12 cells per N). The rungs are centred as in § The fold test, on the measured
N = 5 edges of § Three checks on egidius; at N = 5 the command gives the rungs that ran there.

**The predictions, written before the runs:** the 1e-6 edge ξ*

<!-- results: labels=2 -->
| γ/u_max | N | if ξ | if ε/H | if $\varepsilon/h_{\mathrm{GLL,min}}$ |
|---|---|---|---|---|
| 1/8 | 3 | 2.23 <!-- src: logs/transfer/results.txt#line:edge6 rk_h64 gamma 0.125!pick=1 --> | 1.34 <!-- src: =a*3/5; a=logs/transfer/results.txt#line:edge6 rk_h64 gamma 0.125!pick=1 --> | 3.15 <!-- src: =a*3*b/(5*c); a=logs/transfer/results.txt#line:edge6 rk_h64 gamma 0.125!pick=1; b=sweep/surrogate_curve_N3.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |
| 1/8 | 7 | 2.23 <!-- src: logs/transfer/results.txt#line:edge6 rk_h64 gamma 0.125!pick=1 --> | 3.12 <!-- src: =a*7/5; a=logs/transfer/results.txt#line:edge6 rk_h64 gamma 0.125!pick=1 --> | 1.70 <!-- src: =a*7*b/(5*c); a=logs/transfer/results.txt#line:edge6 rk_h64 gamma 0.125!pick=1; b=sweep/surrogate_curve_N7.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |
| 1 | 3 | 1.32 <!-- src: logs/transfer/results.txt#line:edge6 rk_h64 gamma 1.000!pick=1 --> | 0.79 <!-- src: =a*3/5; a=logs/transfer/results.txt#line:edge6 rk_h64 gamma 1.000!pick=1 --> | 1.87 <!-- src: =a*3*b/(5*c); a=logs/transfer/results.txt#line:edge6 rk_h64 gamma 1.000!pick=1; b=sweep/surrogate_curve_N3.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |
| 1 | 7 | 1.32 <!-- src: logs/transfer/results.txt#line:edge6 rk_h64 gamma 1.000!pick=1 --> | 1.85 <!-- src: =a*7/5; a=logs/transfer/results.txt#line:edge6 rk_h64 gamma 1.000!pick=1 --> | 1.01 <!-- src: =a*7*b/(5*c); a=logs/transfer/results.txt#line:edge6 rk_h64 gamma 1.000!pick=1; b=sweep/surrogate_curve_N7.txt#line:h_min/H!last; c=sweep/surrogate_curve_N5.txt#line:h_min/H!last --> |

- **Expected: ξ,** as for the drop. A hypothesis is kept if the measured edge is within ×1.25, N = 5's rung step, of its value at both N and both γ.
- **One cell had run by then,** the scripts' test on egidius: N = 3, γ/u_max 1, ξ 1.33, worst 2.9e-10 <!-- src: logs/rk_ladder/N3_test.csv#line:rk_x1p3322_g1p00000!pick=7 -->. It already speaks against $\varepsilon/h_{\mathrm{GLL,min}}$ there.
- **A short N = 7 test, γ/u_max 1, ξ 1.25, to t = 1.1:** already 2.4e-5 <!-- src: logs/rk_ladder/intervals.txt#line:n7 interval 2 last!last --> just before t = 1, so the 1e-6 edge is above 1.25 there. That speaks against
  $\varepsilon/h_{\mathrm{GLL,min}}$ (1.01) at N = 7 too.
- **In that test the overshoot grows between the re-initializations and falls right after each:** in the last 0.1 before the events up to 5.4e-6 <!-- src: logs/rk_ladder/intervals.txt#line:n7 interval 1 last!last --> and
  2.4e-5 <!-- src: logs/rk_ladder/intervals.txt#line:n7 interval 2 last!last -->, and below 1e-10 within 200 steps after them. So the edge under strain may depend on the re-initialization interval. Not
  tested. At N = 5, same γ/u_max and ξ, the overshoot also grows, but it starts to fall before the events.
- **At γ/u_max 1/8 the edge is soft:** at N = 5 the worst falls only from 5.4e-6 to 3.1e-7 over the rungs around it, so read γ/u_max 1 first.
- **What changes with N besides the mesh:** Δt (the grid's rule) and the pseudo-step of the re-initialization, $\Delta\tau=H/(N+1)$
  (`../METHOD.md` §6). The interval 0.5, the extent 25H, the sign width and the seed scale do not. A shift can therefore also come from the events.
- **First a check of the machine:** the first four N = 5 cells, γ/u_max 1/8 and ξ 1.00–1.95, against egidius.

**Results** (Arrhenius; cells in `../logs/arrhenius/rk_N{3,7}/`, edges and ratios in `../logs/arrhenius/rk_report.txt`; N = 5 from § Three checks on egidius). The worst comes from the every-100-steps log, a lower bound: spikes between the logged steps are missed.

<!-- results: labels=2 -->
| γ/u_max | N | 1e-6 edge ξ* | between the rungs |
|---|---|---|---|
| 1/8 | 3 | not reached | see below |
| 1/8 | 7 | 2.58 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 2.5256 (1.61e-06)!pick=1 --> | 2.53 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 2.5256 (1.61e-06)!pick=2 --> and 3.03 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 2.5256 (1.61e-06)!pick=4 --> |
| 1 | 3 | 1.13 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 1.1102 (2.73e-06)!pick=1 --> | 1.11 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 1.1102 (2.73e-06)!pick=2 --> and 1.33 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 1.1102 (2.73e-06)!pick=4 --> |
| 1 | 7 | 1.66 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 1.4973 (6.82e-04)!pick=1 --> | 1.50 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 1.4973 (6.82e-04)!pick=2 --> and 1.80 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 1.4973 (6.82e-04)!pick=4 --> |

- **No hypothesis holds in every cell.**
  - ξ holds at N = 3, γ/u_max 1 (×0.86 <!-- src: logs/arrhenius/rk_report.txt#line:measured/predicted 0.858!pick=1 -->) and at N = 7, 1/8 (×1.16 <!-- src: logs/arrhenius/rk_report.txt#line:measured/predicted 1.158!pick=1 -->). It misses N = 7, γ/u_max 1 by a hair (×1.254 <!-- src: logs/arrhenius/rk_report.txt#line:measured/predicted 1.254!pick=1 -->).
  - ε/H holds both N = 7 cells and misses N = 3 (×1.43 <!-- src: logs/arrhenius/rk_report.txt#line:measured/predicted 1.434!pick=1 -->).
  - $\varepsilon/h_{\mathrm{GLL,min}}$ misses in every cell.
- **At γ/u_max 1 the edge rises with N:** it is ξ 1.13 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 1.1102 (2.73e-06)!pick=1 -->, 1.32 <!-- src: logs/transfer/results.txt#line:edge6 rk_h64 gamma 1.000!pick=1 --> and 1.66 <!-- src: logs/arrhenius/rk_report.txt#line:rungs 1.4973 (6.82e-04)!pick=1 --> at N = 3, 5, 7. Rigid motion folds more tightly, but not exactly. At γ/u_max 1 N = 7's edge is ×1.07 <!-- src: =a/b; a=logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 1.0000 N 7!pick=2; b=logs/arrhenius/figs/edges_collapse.txt#line:edge6 drop gamma 1.0000 N 5!pick=2 --> N = 5's on the drop and ×1.18 <!-- src: =a/b; a=logs/arrhenius/zedges.txt#line:edge6 zalesak N 7 gamma 1.0000!pick=2; b=logs/arrhenius/zedges.txt#line:edge6 zalesak N 5 gamma 1.0000!pick=2 --> on Zalesak (§ The grids on Arrhenius), against ×1.25 <!-- src: logs/arrhenius/rk_report.txt#line:measured/predicted 1.254!pick=1 --> here. So strain widens the spread over N, provisionally: 11 of the 12 N = 7 cells vary across the z-layers by more than 0.01 (flag ZSPREAD in `rk_report.txt`), and at N = 7 the re-distancing length changes the worst (`../rider_kothe/README.md` § The z-variation at N = 7).
- **N = 3 at γ/u_max 1/8: start spikes set the edge.**
  - In the every-100-steps log ξ 2.25 and 2.70 are bounded: 8.4e-8 <!-- src: logs/arrhenius/rk_report.txt#line:0.125  2.2471!pick=2 --> and 4.8e-7 <!-- src: logs/arrhenius/rk_report.txt#line:0.125  2.6966!pick=2 -->.
  - The top rung, ξ 3.24, reaches 2.0e-6 <!-- src: logs/arrhenius/rk_report.txt#line:0.125  3.2359!pick=2 --> in one spike at the first logged step, t = 0.0002 <!-- src: logs/arrhenius/rk_report.txt#line:0.125  3.2359!pick=3 -->. 
  - Rerun with the every-step log, all three peak in the first 12 steps, at the box edge: 5.3e-7 <!-- src: logs/arrhenius/zstart/an-7300029.out#line:rk_x2p2!pick=0 -->, 2.6e-6 <!-- src: logs/arrhenius/zstart/an-7300029.out#line:rk_x2p7!pick=0 --> and 9.5e-6 <!-- src: logs/arrhenius/zstart/an-7298951.out#line:p_rk_N3!pick=0 --> (`../logs/arrhenius/zstart/`). So ξ 2.25 is bounded and 2.70 and 3.24 are not, from φ's jump at the box edge at the start, not from the strain.

## The H check

Does the rule hold at another H? N = 5, γ/u_max 1/8, H = 1/25 and 1/100, on rungs of the H = 1/50 ladders, so every cell has
its H = 1/50 partner (`gen_sweep.py hcheck <root> --N 5 --H 1/25`, one root per H):

| case | ξ | run | scored |
|---|---|---|---|
| Zalesak | 0.7124, 0.8549, 1.0259, 1.2311, 1.4773 | T = 2 | everything |
| drop | 0.9467, 1.1361, 1.3633, 1.6359, 1.9631 | the first 5 % of T | worst only: it is not back at its start |

Cost: the H = 1/50 cells' seconds times elements × steps, ×8 at H = 1/100 and ×1/8 at 1/25: about 9 GPU-h, nearly all of it
Zalesak at 1/100.

**The criterion, written before the runs.** Overshoot decides. At both H, each edge stays within one ladder step (×1.2) of its
value at H = 1/50. Then N = 7 runs; otherwise stop and ask the user. $E_s$ and $E_r$ are reported next to the edges and are
not part of pass or fail.

<!-- results: labels=1 -->
| edge at H = 1/50, N = 5 | ξ | range allowed |
|---|---|---|
| Zalesak, 1e-3 | 0.93 <!-- src: logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 5!pick=2 --> | 0.78 <!-- src: =a/1.2; a=logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 5!pick=2 -->–1.12 <!-- src: =a*1.2; a=logs/fold/figs/zalesak_fold.txt#line:edge3 gamma 0.1250 N 5!pick=2 --> |
| Zalesak, 1e-6 | 1.11 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=2 --> | 0.92 <!-- src: =a/1.2; a=logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=2 -->–1.33 <!-- src: =a*1.2; a=logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 5!pick=2 --> |
| drop, 1e-6 | 1.27 <!-- src: logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2 --> | 1.06 <!-- src: =a/1.2; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2 -->–1.53 <!-- src: =a*1.2; a=logs/fold/figs/drop_fold.txt#line:gamma 0.1250 N 5!pick=2 --> |
| drop, 1e-12 | 1.59 <!-- src: logs/fold/figs/drop_fold.txt#line:edge12 gamma 0.1250 N 5!pick=2 --> | 1.32 <!-- src: =a/1.2; a=logs/fold/figs/drop_fold.txt#line:edge12 gamma 0.1250 N 5!pick=2 -->–1.90 <!-- src: =a*1.2; a=logs/fold/figs/drop_fold.txt#line:edge12 gamma 0.1250 N 5!pick=2 --> |

- **The rungs cover every range.** The drop's top rung, 1.9631, is above the 1e-12 edge's upper limit; an edge not reached by
  then has moved too far.
- **Two edges have nothing to compare with at H = 1/50:** the drop's 1e-3 edge lies below its ladder, and Zalesak does not
  reach 1e-12. They are reported if they appear.
- Zalesak's lowest rung, 0.7124, is one step below its lowest $E_r$ at H = 1/50, 0.8549, so a best shape that moves lower shows.

## Measures

`measure_sweep.py` scores the end frame against the exact shape at the frame's own time. Neko's accumulated time
can end one round-off short of T, so it takes one more step and writes the end frame at T + Δt.

- E_r, E_s, E_v: the relative L1, shape and volume errors of Saini & Tomboulides (JCP 2026), Eqs. (79)–(81), as
  `../post/norms.py` computes them (denominator: the exact area).
- E_sharp is ∫|φ − H_exact| / ∫H_exact, H_exact the indicator of the exact shape. It keeps the width of the profile, which E_r
  leaves out. φ's element polynomials are integrated on 24×24 Gauss points per element (`../tests/test_norms.py`, C4).
- E_s counts GLL nodes on either side of a sharp Heaviside, so it is quantised. At N = 6 an element-centre node
  row lies on Zalesak's slot top, y = 0.85 = 42.5 H. d_mean, the mean distance between the computed φ = 0.5 contour and
  the exact boundary in units of H, is not quantised.
- Rider–Kothe is scored at T only, where the exact shape is the disk again; $E_s$ is against the marker-advected interface, as `../post/score.py`.
- The contour is that of each element's polynomial, and distances are to the curves, not to sampled points
  (`../tests/test_norms.py`: exact on shapes with a known answer, down to 1e-5 H).
- d_mean0 is d_mean of the t = 0 frame: how far the polynomial through the exact nodal profile is off.
- worst is the largest overshoot of φ outside [0, 1] over the `bnd` lines and both frames. The `bnd` line prints
  under $=-\min\phi$ and over $=\max\phi-1$, each to 4 digits, the largest over every step since the line before.
  **The results on this page are older:** their `bnd` lines give step 1 and every 100th step only, so a shorter spike is missed. The pilots' logs printed $\min\phi$ and $\max\phi$
  instead, so between their two frames an overshoot above 1 smaller than about 5e-5 reads as 0.

## Checks before the grid

- **Scoring:** on main's gate frames of the two base cells, `measure_sweep.py` reproduces `score.json`'s $E_r$, $E_s$
  and $E_v$ to every printed digit (Zalesak $E_r$ 0.005310 <!-- src: zalesak_disk/logs/gate/dev/zalesak_e0p2449_g0p5/score.json#last.E_r -->,
  drop $E_r$ 4.727e-5 <!-- src: advecting_drop/logs/gate/dev/drop_e0p2449_g0p5/score.json#last.E_r -->). Its worst
  is larger than `score.json`'s, because it also reads the `bnd` lines.
- **Cross-machine:** run the two base cells on Arrhenius at N = 5 and compare them with `../logs/gate/envelope/BANDS.md`.
  This branch's own cells are the reference, not the pilots below.

## The pilots (old code)

The 3×3 pilots ran on the old branch (`eriksie/psi-transport/clean-setup`) at N = 5, 6 and 7, on egidius's RTX 3090,
one cell at a time. Their results are `pilots/pilot_N*.csv` (time-aware, as `measure_sweep.py`). The predictions and
verdicts are in the old checkout, `examples/zalesak_disk/logs/sweep_n{5,6,7}_2026-11-06/PREREGISTERED.txt`.

**Not comparable cell by cell with this branch.** Two things differ:
- ψ at t = 0 was the exact distance (that user file's `psi_init` default, `exact`). Here it is the inverse tanh map of φ.
- `svv_psi` used a uniform $u_{\max}$. Here it uses the local $|\mathbf u|$.

Their contour columns ($d_{mean}$, $d_{max}$, $d_{mean0}$) are re-scored from the old frames with this branch's `../post/norms.py`.

**The maps.** `heatmap.py sweep pilots/pilot_N<N>.csv pilot_N<N> --label "old-code pilot" --axis eps` draws the pilots.
The main maps are boundedness and shape error. Each link below
reads one cell of its map: the worst overshoot at ε/H 0.1, γ/u_max 1/8, and $E_s$ at γ/u_max 1/8,
ε/H 0.2449 (Zalesak) or 0.1 (drop).

| N | Zalesak, worst | Zalesak, $E_s$ | drop, worst | drop, $E_s$ |
|---|---|---|---|---|
| 5 | [0.031](pilots/figs/pilot_N5_zalesak_bounded.png) <!-- src: sweep/pilots/pilot_N5.csv#line:zalesak_x0p1000_g0p1250 --> | [9.2e-5](pilots/figs/pilot_N5_zalesak_shape.png) <!-- src: sweep/pilots/pilot_N5.csv#line:zalesak_x0p2449_g0p1250 --> | [0.049](pilots/figs/pilot_N5_drop_bounded.png) <!-- src: sweep/pilots/pilot_N5.csv#line:drop_x0p1000_g0p1250 --> | [4.6e-4](pilots/figs/pilot_N5_drop_shape.png) <!-- src: sweep/pilots/pilot_N5.csv#line:drop_x0p1000_g0p1250 --> |
| 6 | [0.018](pilots/figs/pilot_N6_zalesak_bounded.png) <!-- src: sweep/pilots/pilot_N6.csv#line:zalesak_x0p1000_g0p1250 --> | [1.8e-3](pilots/figs/pilot_N6_zalesak_shape.png) <!-- src: sweep/pilots/pilot_N6.csv#line:zalesak_x0p2449_g0p1250 --> | [0.022](pilots/figs/pilot_N6_drop_bounded.png) <!-- src: sweep/pilots/pilot_N6.csv#line:drop_x0p1000_g0p1250 --> | [8.8e-5](pilots/figs/pilot_N6_drop_shape.png) <!-- src: sweep/pilots/pilot_N6.csv#line:drop_x0p1000_g0p1250 --> |
| 7 | [7.0e-3](pilots/figs/pilot_N7_zalesak_bounded.png) <!-- src: sweep/pilots/pilot_N7.csv#line:zalesak_x0p1000_g0p1250 --> | [7.5e-5](pilots/figs/pilot_N7_zalesak_shape.png) <!-- src: sweep/pilots/pilot_N7.csv#line:zalesak_x0p2449_g0p1250 --> | [6.3e-3](pilots/figs/pilot_N7_drop_bounded.png) <!-- src: sweep/pilots/pilot_N7.csv#line:drop_x0p1000_g0p1250 --> | [6.9e-5](pilots/figs/pilot_N7_drop_shape.png) <!-- src: sweep/pilots/pilot_N7.csv#line:drop_x0p1000_g0p1250 --> |

The dashed line on the boundedness maps is the crossover line of Mirjalili, Ivey & Mani (JCP 2020), Eq. (17):
$\varepsilon/\Delta x\geq(1+u_{\max}/\gamma)/2$.
- It is a condition on their semi-discrete scheme: second-order central differences on a uniform staggered mesh,
  where it makes the stencil's off-diagonal coefficients non-negative. They prove boundedness with explicit Euler and
  show it numerically for RK2, RK3 and RK4 under a diffusive time-step limit.
- Neither half holds here: GLL at N = 5–7 has positive off-diagonal entries (§ The prediction, below), and BDF3/EXT3
  is not an RK scheme. The line is drawn at Δx = H/N, the mean GLL spacing, as a reference, not a bound.

Secondary: `pilots/figs/pilot_N<N>_<case>_more.png` ($E_r$, $\lvert E_v\rvert$, $d_{mean}/H$). Every figure is also a PDF and an SVG. The N = 5 and 6 values match
the old branch's maps of the same csvs in every cell.

**The prediction, written before the runs.**
- A discrete maximum-principle (M-matrix) test of the linearised φ operator reproduces Mirjalili et al.'s bound cell
  for cell at N = 1. At N = 5 its region is empty: the GLL stiffness has positive off-diagonal entries. So it
  predicts nothing for this discretisation.
- The prediction is therefore `surrogate1d.py`: Neko's φ step in 1D on a translated slab (`surrogate_map_N*.txt`).
  At N = 5 the worst stays ≤ 1e-6 from ε/H 0.4451 at γ/u_max ≥ 1/16 (3.4e-6 <!-- src: sweep/surrogate_map_N5.txt#line:eps/H 0.4451!pick=1 --> at 1/32), 0.3302 from γ/u_max 1/8, 0.2449 from 1/4, and 0.1817
  from 1. It is never bounded at ε/H ≤ 0.1348. Its error falls with ε/H and with γ: no optimum inside the grid in 1D.

**What the pilots showed** (N = 5, 6, 7 in that order):
- **ε/H 0.1 is unbounded.** Zalesak's worst at γ/u_max 1/8 is 0.031 <!-- src: sweep/pilots/pilot_N5.csv#line:zalesak_x0p1000_g0p1250 -->,
  0.018 <!-- src: sweep/pilots/pilot_N6.csv#line:zalesak_x0p1000_g0p1250 -->, 0.007 <!-- src: sweep/pilots/pilot_N7.csv#line:zalesak_x0p1000_g0p1250 -->.
  At γ/u_max 2 it diverges, later as N rises: t = 0.31 <!-- src: sweep/pilots/pilot_N5.csv#line:zalesak_x0p1000_g2p0000 -->,
  0.37 <!-- src: sweep/pilots/pilot_N6.csv#line:zalesak_x0p1000_g2p0000 -->, 0.71 <!-- src: sweep/pilots/pilot_N7.csv#line:zalesak_x0p1000_g2p0000 -->.
- **ε/H 0.2449 is bounded** in both cases at every γ, and the worst falls with γ. The one exception is the drop at
  N = 5, γ/u_max 1/8: 5.9e-6 <!-- src: sweep/pilots/pilot_N5.csv#line:drop_x0p2449_g0p1250 -->.
- **ε/H 0.6:** the drop stays in [0, 1]. Zalesak's worst is 2–4e-7 at γ/u_max 1/8 and 1/2 and about 4e-8 at 2, at
  every N. The slot corners may set that floor; nobody has tested it.
- **Best bounded Zalesak cell: ε/H 0.2449, γ/u_max 1/8, at every N.** $d_{mean}$ = 6.9e-3 <!-- src: sweep/pilots/pilot_N5.csv#line:zalesak_x0p2449_g0p1250 -->,
  5.2e-3 <!-- src: sweep/pilots/pilot_N6.csv#line:zalesak_x0p2449_g0p1250 -->, 4.4e-3 <!-- src: sweep/pilots/pilot_N7.csv#line:zalesak_x0p2449_g0p1250 --> H.
  Unbounded ε/H 0.1 cells have a lower $d_{mean}$ at N = 6 and 7 (both completed ones), not at N = 5.
- **Zalesak's shape worsens with ε/H and with γ** from ε/H 0.2449 up, in $E_s$ and $d_{mean}$. The exception is
  γ/u_max 2, N = 6 and 7, where $d_{mean}$ (and at N = 6 also $E_s$) falls from ε/H 0.2449 to 0.6.
- **$E_s$ is a node count at even N.** At N = 6, 26 GLL nodes lie on Zalesak's boundary, against 5 at odd N: the
  slot top y = 0.85 is an element-centre row. The best cell's $E_s$ is 9.2e-5 <!-- src: sweep/pilots/pilot_N5.csv#line:zalesak_x0p2449_g0p1250 -->,
  1.8e-3 <!-- src: sweep/pilots/pilot_N6.csv#line:zalesak_x0p2449_g0p1250 -->, 7.5e-5 <!-- src: sweep/pilots/pilot_N7.csv#line:zalesak_x0p2449_g0p1250 -->.
  Compare across N with $d_{mean}$.
- **The drop's $d_{mean}$ falls with ε/H and with N:** at γ/u_max 1/8 and N = 5, from 2.4e-4 <!-- src: sweep/pilots/pilot_N5.csv#line:drop_x0p2449_g0p1250 --> H at ε/H 0.2449 to
  5.3e-6 <!-- src: sweep/pilots/pilot_N5.csv#line:drop_x0p6000_g0p1250 --> H at 0.6.
- **Mass and z:** $|E_v|$ ≤ 6.7e-12 and zspread ≤ 1.1e-9 in every completed cell.

## Running

Locally, with the Neko environment on PATH (`../env/setup-env-cuda.sh`):

```bash
cd examples/psi_cdi/sweep
python3 gen_sweep.py pilot /scratch/sweep_N5 --N 5
./run_sweep.sh build /scratch/sweep_N5
PYTHON=/lscratch/sieburgh/local/venv-neko/bin/python ./run_sweep.sh all /scratch/sweep_N5
```

`all` runs every cell, then `measure`: `results.csv` and the maps in `/scratch/sweep_N5/figs/`
(`sweep_N5_<case>_bounded.png`, `_shape.png`, `_more.png`).

On Arrhenius (`../env/arrhenius-cuda.sh`): build on a GPU node, because the GPU nodes are aarch64 and the login
node is x86_64 (`Rostam/ARRHENIUS.md`). One root per N and H. Run its cells with `sbatch --array=0-27 --time=<limit>
arrhenius.slurm <root>`: 28 tasks of 4 cells, each task one case, so its four cells take about the same time. An edge root has 70 cells: `--array=0-17`.
A task whose cell fails ends as FAILED, after its other cells finish; `<root>/timing.txt` names the cell.
A Rider–Kothe root has 12: `--array=0-2`. An H-check root has 10: `--array=0-2`; at H = 1/100 a Zalesak cell takes about 8 times its H = 1/50 time. Then
`./run_sweep.sh manifest <root>` and `sbatch measure.slurm <root>`. The maps need kthviz (`../post/style.py`):
`measure.slurm` draws them if kthviz is on `KTHVIZ_PATH`; otherwise copy `results.csv` back and run
`./run_sweep.sh maps <root>` locally.

The 18 N = 3 ladder cells ran there on 2026-12-22, four at a time, and match egidius (`TODOs.md`). Seconds per cell: drop 24–30,
Zalesak 54–61, against 32–37 and 85–94 on egidius.

Run directories hold every frame. Keep them on scratch storage and copy only `manifest.csv`, `results.csv`,
`figs/`, `timing.txt`, `binaries.txt` and the `output/MANIFEST` files.
