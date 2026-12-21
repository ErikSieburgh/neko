# The (ξ, γ/u_max) sweep

How the CDI parameters set boundedness and shape error, on one plane shared by N = 5, 6 and 7: $\xi=N\varepsilon/H$,
the width over the mean GLL spacing, against $\gamma/u_{\max}$. A reader with order N and element size H reads $\xi$
off the maps and sets $\varepsilon=\xi H/N$. Two cases: Zalesak's
disk (`../zalesak_disk`) and the diagonal drop (`../advecting_drop`). Every cell is one Neko run.

## Files

| file | what it does |
|---|---|
| `gen_sweep.py pilot\|full\|ladder <root> --N n [--c0 c] [--case c]` | writes `<root>/{zalesak,drop}/<tag>/<tag>.case` and `<root>/manifest.csv` (pilot: 18 cells; full: 112; ladder: 12 for the drop, 6 for Zalesak with `--case zalesak`, § The fold test) |
| `run_sweep.sh build <root>` | writes `<root>/box.nmsh` with genmeshbox, makeneko each case from `common/psi_cdi.f90` and its `.f90`, links `./neko` into every cell, writes `<root>/dirlist.txt` |
| `run_sweep.sh cell <root> <k>` / `all <root>` | runs manifest row k (or every row, then `measure`) with `$LAUNCH` (default `mpirun --bind-to none -np 1`), then writes the cell's `output/MANIFEST` |
| `run_sweep.sh measure <root>` / `maps <root>` | `measure_sweep.py <root>` (scores, then maps) / only the maps from `<root>/results.csv`; `$PYTHON` (default `python3`) runs both |
| `run_sweep.sh manifest <root>` | writes `output/MANIFEST` in every cell run by another launcher (a job array over `dirlist.txt`) |
| `measure_sweep.py <root> [out.csv] [--no-maps]` | E_r, E_s, E_v, worst overshoot, zspread, contour distance d_mean/d_max/d_mean0 → `<root>/results.csv`, then `heatmap.py sweep` on it |
| `arrhenius.slurm <root>` | the cells as an Arrhenius GPU job array, 4 cells per task, one per GH200 (untested) |
| `measure.slurm <root>` | `measure_sweep.py` as an Arrhenius CPU job (partition fat, `$WORK/apps/venv-neko-post`) |
| `heatmap.py sweep <csv> <tag> [case] [--label TEXT] [--axis xi\|eps]` | per case, next to the csv in `figs/`: `<tag>_<case>_bounded` (worst overshoot), `_shape` ($E_s$), `_more` ($E_r$, $\lvert E_v\rvert$, $d_{mean}/H$) |
| `heatmap.py edge <dir> <tag> <csv>...` | per case, the bounded edge of every csv (one N each) as a step line on the shared (ξ, γ/u_max) plane |
| `heatmap.py fold <dir> <tag> <csv>...` | the fold test: worst against ξ, a curve per N (ladder csvs), a panel per γ/u_max; each N's edge ξ* and its shift onto N = 5 → `<dir>/<tag>_fold.{png,pdf,svg,txt}` |
| `heatmap.py shape <dir> <tag> <csv>...` | the fold test's shape check: $d_{mean}/H$, $d_{mean}/d_{mean0}$ and $E_r$ against ξ, a curve per N, a column per γ/u_max; each curve's log-ξ shift onto N = 5 → `<dir>/<tag>_shape.{png,pdf,svg,txt}` |
| `surrogate1d.py map --N n` | the 1D prediction → `surrogate_map_N<n>.{npz,txt}`; `gen_sweep.py full` places the repeat cells from it |
| `surrogate1d.py curve --N n` | worst against ξ (×1.05 apart) at γ/u_max 1/8 and 1, and its edge ξ* → `surrogate_curve_N<n>.{npz,txt}`; `gen_sweep.py ladder` centres on the N = 5 edge |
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

Fixed in every cell (`gen_sweep.py`): H = 1/50 on the unit square, 50×50×1 elements; BDF3/EXT3; dealias on;
`reinitialize` false, so ψ at t = 0 is the inverse tanh map of φ and is then transported; `svv_psi` c0 = 0.1 at
N/2; φ's solver tolerance 1e-12; frames at t = 0 and T only; the `bnd` log line every 100 steps
(`LOG_EVERY` in `../common/psi_cdi.f90`). Every other key comes from `zalesak_e0p2449_g0p5.case` and
`drop_e0p2449_g0p5.case`. The N = 5 Zalesak cell at ξ 1.2245, γ/u_max 1/2 equals the shipped
`zalesak_e0p2449_g0p5.case` except for the mesh path and the output directory.

Δt is the same for every grid cell of one N. It is the N = 5 step count scaled by h_GLL,min(5)/h_GLL,min(N), so the
compression number γ u_max Δt / h_GLL,min at γ/u_max = 2 changes by at most 0.0001 across N, and stays below the 0.05 that
`psi_cdi.f90` enforces (`C_COMP_MAX`):

| N | Zalesak steps / Δt | drop steps / Δt | compression number at γ/u_max = 2 (Zalesak / drop) | old pilot s per cell (Zalesak / drop) |
|---|---|---|---|---|
| 5 | 80000 / 2.50e-5 | 28800 / 4.91e-5 | 0.0473 / 0.0418 | 913 / 328 |
| 6 | 110800 / 1.81e-5 | 39900 / 3.54e-5 | 0.0472 / 0.0418 | 1936 / 748 |
| 7 | 146600 / 1.36e-5 | 52800 / 2.68e-5 | 0.0473 / 0.0418 | 4351 / 1492 |

Steps, Δt and compression numbers: `gen_sweep.py` output. Seconds: the mean over each case's completed cells in
`pilots/timing_N*.txt`, host egidius (RTX 3090), one cell at a time, old code. This branch's base cells at N = 5 took
642–671 s (Zalesak) and 234–245 s (drop) on the same GPU (`../*/logs/gate/dev/*/time.log`). Scaled by the pilots'
N-ratios, one grid of 112 cells is about 14 GPU-hours at N = 5, 30 at N = 6 and 67 at N = 7.

## Why ξ, and N as a sampled third axis

- **ξ lines up the bounded edge across N.** On the drop at N = 3, 5 and 7 it does to within ×1.07 (§ The fold test). In the 1D surrogate the smallest bounded row moves little with N on ξ;
  on ε/H it falls with N, and on $\varepsilon/h_{\mathrm{GLL,min}}$ it rises with N:

| γ/u_max | smallest bounded ξ, N = 5 | N = 6 | N = 7 |
|---|---|---|---|
| 1/8 | 1.65 <!-- src: =5*a; a=sweep/surrogate_map_N5.txt#line:eps/H 0.3302!pick=0 --> | 1.47 <!-- src: =6*a; a=sweep/surrogate_map_N6.txt#line:eps/H 0.2449!pick=0 --> | 1.71 <!-- src: =7*a; a=sweep/surrogate_map_N7.txt#line:eps/H 0.2449!pick=0 --> |
| 2 | 0.91 <!-- src: =5*a; a=sweep/surrogate_map_N5.txt#line:eps/H 0.1817!pick=0 --> | 1.09 <!-- src: =6*a; a=sweep/surrogate_map_N6.txt#line:eps/H 0.1817!pick=0 --> | 0.94 <!-- src: =7*a; a=sweep/surrogate_map_N7.txt#line:eps/H 0.1348!pick=0 --> |

  Bounded: worst ≤ 1e-6 (`surrogate_map_N*.txt`, `## worst`). The surrogate's rows are the old ε/H grid; the
  table converts them.
- **Shape error does not line up on any of the three.** In the pilots, Zalesak's $d_{mean}$ falls with N at a fixed
  ξ, ε/H or $\varepsilon/h_{\mathrm{GLL,min}}$. So the shape maps stay one per N; the boundedness edge of all three N
  goes on one map (`heatmap.py edge`).
- **γ stays γ/u_max.** At a fixed ξ the edge sits at the same γ/u_max at every N, and Δt is scaled per N, so the
  compression number does not change with N.
- **N = 5, 6, 7 all run the full grid:** 112 cells each, 336 in all, about 14 + 30 + 67 GPU-h at RTX 3090 speed
  (§ The grid). N = 6's $E_s$ counts nodes (§ The pilots), so its map is read through $d_{mean}$. Whether a ξ-diagonal
  at N = 6 is enough is decided from the N = 5 timings on Arrhenius.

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
- **Scope:** one case, the smooth drop, and boundedness only. Shape error: § Shape above the t = 0 floor.
- **Cost on egidius (RTX 3090):** 32 <!-- src: logs/fold/N3/timing.txt#line:drop_x0p8713_g0p12500!last -->–37 <!-- src: logs/fold/N3/timing.txt#line:drop_x1p2675_g1p00000!last --> s per cell at N = 3, 230 <!-- src: logs/fold/N5/timing.txt#line:drop_x0p9467_g0p12500!last -->–255 <!-- src: logs/fold/N5/timing.txt#line:drop_x1p3773_g1p00000!last --> s at N = 5, 1011 <!-- src: logs/fold/N7/timing.txt#line:drop_x0p9793_g0p12500!last -->–1139 <!-- src: logs/fold/N7/timing.txt#line:drop_x1p4246_g1p00000!last --> s at N = 7.

### Stage 2: Zalesak

Zalesak's disk at γ/u_max 1/8, N = 3, 5, 7, six ξ ×1.2 apart (`gen_sweep.py ladder --case zalesak`, 18 cells).
It tests the fold under a nonuniform rotation and with slot corners. In the old-code pilots its worst at large ξ is a
floor of 2–4e-7 that the slot corners set (§ The pilots), below the 1e-6 edge.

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
- **Above the edge the worst falls with N, to a floor set by the slot corners.** At the top rung it is
  8.2e-7 <!-- src: logs/fold/Z3/results.csv#line:zalesak_x1p6315_g0p12500!pick=7 -->, 2.1e-8 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x1p7727_g0p12500!pick=7 --> and
  5.3e-10 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p8337_g0p12500!pick=7 --> at N = 3, 5, 7; at N = 3 it rises with ξ above the edge and stays
  within ×1.3 of the threshold. So the whole-curve fit does not apply here (rms 1.2 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 3!pick=7 --> and 1.8 <!-- src: logs/fold/figs/zalesak_fold.txt#line:gamma 0.1250 N 7!pick=7 --> decades);
  the edge crossing does.
- **Cost on egidius:** 85 <!-- src: logs/fold/Z3/timing.txt#line:zalesak_x0p6557_g0p12500!last -->–94 <!-- src: logs/fold/Z3/timing.txt#line:zalesak_x1p6315_g0p12500!last --> s per cell at N = 3,
  608 <!-- src: logs/fold/Z5/timing.txt#line:zalesak_x0p7124_g0p12500!last -->–991 <!-- src: logs/fold/Z5/timing.txt#line:zalesak_x1p7727_g0p12500!last --> s at N = 5,
  2810 <!-- src: logs/fold/Z7/timing.txt#line:zalesak_x1p8337_g0p12500!last -->–3729 <!-- src: logs/fold/Z7/timing.txt#line:zalesak_x1p0612_g0p12500!last --> s at N = 7.

### Shape above the t = 0 floor

$d_{mean0}$, the contour error of the t = 0 field, is a floor that falls with N. $d_{mean}/d_{mean0}$ is the error above
it. $E_r$ has no such floor: φ at t = 0 is the exact profile at the nodes, so $E_r(0)$ is round-off and $E_r/E_r(0)$
is not plotted. `heatmap.py shape` fits each curve's log-ξ shift onto N = 5's, as for the edge; rms is in decades
after the shift, rms0 without it.

<!-- results: labels=3 -->
| case | γ/u_max | N | $d_{mean}/H$: shift (rms; rms0) | $d_{mean}/d_{mean0}$: shift (rms; rms0) | $E_r$: shift (rms; rms0) |
|---|---|---|---|---|---|
| drop | 1/8 | 3 | 1.53 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 0.1250 N 3!pick=2 --> (0.02 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 0.1250 N 3!pick=3 -->; 0.13 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 0.1250 N 3!pick=4 -->) | 1.32 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 0.1250 N 3!pick=2 --> (0.021 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 0.1250 N 3!pick=3 -->; 0.029 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 0.1250 N 3!pick=4 -->) | 1.59 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 0.1250 N 3!pick=2 --> (0.083 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 0.1250 N 3!pick=3 -->; 0.93 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 0.1250 N 3!pick=4 -->) |
| drop | 1/8 | 7 | 0.83 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 0.1250 N 7!pick=2 --> (0.0045 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 0.1250 N 7!pick=3 -->; 0.05 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 0.1250 N 7!pick=4 -->) | 0.95 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 0.1250 N 7!pick=2 --> (0.0003 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 0.1250 N 7!pick=3 -->; 0.0018 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 0.1250 N 7!pick=4 -->) | 0.82 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 0.1250 N 7!pick=2 --> (0.077 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 0.1250 N 7!pick=3 -->; 0.48 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 0.1250 N 7!pick=4 -->) |
| drop | 1 | 3 | 1.28 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 1.0000 N 3!pick=2 --> (0.0066 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 1.0000 N 3!pick=3 -->; 0.11 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 1.0000 N 3!pick=4 -->) | 1.09 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 1.0000 N 3!pick=2 --> (0.0061 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 1.0000 N 3!pick=3 -->; 0.013 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 1.0000 N 3!pick=4 -->) | 1.28 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 1.0000 N 3!pick=2 --> (0.057 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 1.0000 N 3!pick=3 -->; 0.42 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 1.0000 N 3!pick=4 -->) |
| drop | 1 | 7 | 0.82 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 1.0000 N 7!pick=2 --> (0.0079 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 1.0000 N 7!pick=3 -->; 0.08 <!-- src: logs/fold/figs/drop_shape.txt#line:d_mean gamma 1.0000 N 7!pick=4 -->) | 0.95 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 1.0000 N 7!pick=2 --> (0.0036 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 1.0000 N 7!pick=3 -->; 0.0073 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 1.0000 N 7!pick=4 -->) | 0.91 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 1.0000 N 7!pick=2 --> (0.033 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 1.0000 N 7!pick=3 -->; 0.18 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 1.0000 N 7!pick=4 -->) |
| zalesak | 1/8 | 3 | 0.53 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d_mean gamma 0.1250 N 3!pick=2 --> (0.53 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d_mean gamma 0.1250 N 3!pick=3 -->; 0.68 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d_mean gamma 0.1250 N 3!pick=4 -->) | 0.53 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d/d0 gamma 0.1250 N 3!pick=2 --> (0.17 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d/d0 gamma 0.1250 N 3!pick=3 -->; 0.46 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d/d0 gamma 0.1250 N 3!pick=4 -->) | 0.53 <!-- src: logs/fold/figs/zalesak_shape.txt#line:E_r gamma 0.1250 N 3!pick=2 --> (0.54 <!-- src: logs/fold/figs/zalesak_shape.txt#line:E_r gamma 0.1250 N 3!pick=3 -->; 0.65 <!-- src: logs/fold/figs/zalesak_shape.txt#line:E_r gamma 0.1250 N 3!pick=4 -->) |
| zalesak | 1/8 | 7 | 1.79 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d_mean gamma 0.1250 N 7!pick=2 --> (0.15 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d_mean gamma 0.1250 N 7!pick=3 -->; 0.24 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d_mean gamma 0.1250 N 7!pick=4 -->) | 1.59 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d/d0 gamma 0.1250 N 7!pick=2 --> (0.026 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d/d0 gamma 0.1250 N 7!pick=3 -->; 0.24 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d/d0 gamma 0.1250 N 7!pick=4 -->) | 1.49 <!-- src: logs/fold/figs/zalesak_shape.txt#line:E_r gamma 0.1250 N 7!pick=2 --> (0.19 <!-- src: logs/fold/figs/zalesak_shape.txt#line:E_r gamma 0.1250 N 7!pick=3 -->; 0.32 <!-- src: logs/fold/figs/zalesak_shape.txt#line:E_r gamma 0.1250 N 7!pick=4 -->) |

![drop: shape error against ξ](figs/drop_shape.png)

![Zalesak: shape error against ξ](figs/zalesak_shape.png)

- **The drop's contour error is its floor.** $d_{mean}/d_{mean0}$ lies between 0.77 <!-- src: =a/b; a=logs/fold/N3/results.csv#line:drop_x0p6113_g1p00000!pick=9; b=logs/fold/N3/results.csv#line:drop_x0p6113_g1p00000!pick=11 --> and
  1.07 <!-- src: =a/b; a=logs/fold/N3/results.csv#line:drop_x1p2547_g0p12500!pick=9; b=logs/fold/N3/results.csv#line:drop_x1p2547_g0p12500!pick=11 --> in every cell, so raw $d_{mean}$ differs with N because the floor does.
  Above the floor, N = 5 and 7 line up on ξ (shift 0.95 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 0.1250 N 7!pick=2 --> at both γ). N = 3 does at γ/u_max 1
  (shift 1.09 <!-- src: logs/fold/figs/drop_shape.txt#line:d/d0 gamma 1.0000 N 3!pick=2 -->), not at 1/8: there it rises above its floor and returns, while
  N = 5 and 7 approach theirs from below.
- **Raw $d_{mean}$ and $E_r$ do not line up on ξ** on either case. The drop needs shifts of ×1.28 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 1.0000 N 3!pick=2 -->–1.59 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 0.1250 N 3!pick=2 --> at N = 3 and
  ×0.82 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 0.1250 N 7!pick=2 -->–0.91 <!-- src: logs/fold/figs/drop_shape.txt#line:E_r gamma 1.0000 N 7!pick=2 --> at N = 7, the direction of $\varepsilon/h_{\mathrm{GLL,min}}$; $E_r$'s slope also steepens with N.
- **Zalesak's error is far above its floor and does not line up on ξ there either.** $d_{mean}/d_{mean0}$ spans
  4.2 <!-- src: =a/b; a=logs/fold/Z3/results.csv#line:zalesak_x0p6557_g0p12500!pick=9; b=logs/fold/Z3/results.csv#line:zalesak_x0p6557_g0p12500!pick=11 -->–11 <!-- src: =a/b; a=logs/fold/Z3/results.csv#line:zalesak_x1p6315_g0p12500!pick=9; b=logs/fold/Z3/results.csv#line:zalesak_x1p6315_g0p12500!pick=11 --> at N = 3,
  1.8 <!-- src: =a/b; a=logs/fold/Z5/results.csv#line:zalesak_x0p7124_g0p12500!pick=9; b=logs/fold/Z5/results.csv#line:zalesak_x0p7124_g0p12500!pick=11 -->–4.4 <!-- src: =a/b; a=logs/fold/Z5/results.csv#line:zalesak_x1p7727_g0p12500!pick=9; b=logs/fold/Z5/results.csv#line:zalesak_x1p7727_g0p12500!pick=11 --> at N = 5 and
  1.1 <!-- src: =a/b; a=logs/fold/Z7/results.csv#line:zalesak_x0p7369_g0p12500!pick=9; b=logs/fold/Z7/results.csv#line:zalesak_x0p7369_g0p12500!pick=11 -->–3.1 <!-- src: =a/b; a=logs/fold/Z7/results.csv#line:zalesak_x1p8337_g0p12500!pick=9; b=logs/fold/Z7/results.csv#line:zalesak_x1p8337_g0p12500!pick=11 --> at N = 7 over the same ξ range.
  N = 7 lines up with N = 5 only at ξ ×1.59 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d/d0 gamma 0.1250 N 7!pick=2 -->; N = 3 lines up at no shift. Its best fit
  still leaves 0.17 <!-- src: logs/fold/figs/zalesak_shape.txt#line:d/d0 gamma 0.1250 N 3!pick=3 --> decades (×1.5) and sits at the end of the range with three points of overlap.
- **Zalesak's $d_{mean}$ is smallest just below the edge** at N = 5 and 7 (ξ 0.85 <!-- src: logs/fold/Z5/results.csv#line:zalesak_x0p8549_g0p12500!pick=2 --> and 1.06 <!-- src: logs/fold/Z7/results.csv#line:zalesak_x1p0612_g0p12500!pick=2 -->) and grows with ξ above it.

## Measures

`measure_sweep.py` scores the end frame against the exact shape at the frame's own time. Neko's accumulated time
can end one round-off short of T, so it takes one more step and writes the end frame at T + Δt.

- E_r, E_s, E_v: the relative L1, shape and volume errors of Saini & Tomboulides (JCP 2026), Eqs. (79)–(81), as
  `../post/norms.py` computes them (denominator: the exact area).
- E_s counts GLL nodes on either side of a sharp Heaviside, so it is quantised. At N = 6 an element-centre node
  row lies on Zalesak's slot top, y = 0.85 = 42.5 H. d_mean, the mean distance between the computed φ = 0.5 contour and
  the exact boundary in units of H, is not quantised.
- d_mean0 is d_mean of the t = 0 frame: the floor the initial condition sets on this mesh.
- worst is the largest overshoot of φ outside [0, 1] over the `bnd` lines and both frames. The `bnd` line prints
  under $=-\min\phi$ and over $=\max\phi-1$, each to 4 digits. The pilots' logs printed $\min\phi$ and $\max\phi$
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

**Not comparable cell by cell with this branch.** Three things differ:
- ψ at t = 0 was the exact distance (that user file's `psi_init` default, `exact`). Here it is the inverse tanh map of φ.
- `svv_psi` used a uniform $u_{\max}$. Here it uses the local $|\mathbf u|$.
- $d_{mean}$ and $d_{max}$ predate the contour fix `a1064f78a01`: a contour in several pieces got a chord between them.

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
  every N; the slot corners set it.
- **Best bounded Zalesak cell: ε/H 0.2449, γ/u_max 1/8, at every N.** $d_{mean}$ = 7.7e-3 <!-- src: sweep/pilots/pilot_N5.csv#line:zalesak_x0p2449_g0p1250 -->,
  6.0e-3 <!-- src: sweep/pilots/pilot_N6.csv#line:zalesak_x0p2449_g0p1250 -->, 5.1e-3 <!-- src: sweep/pilots/pilot_N7.csv#line:zalesak_x0p2449_g0p1250 --> H.
  That is 2.5–3.6× its t = 0 floor $d_{mean0}$. Some unbounded ε/H 0.1 cells have a lower $d_{mean}$: both completed
  ones at N = 7, the γ/u_max 1/2 one at N = 6.
- **Shape worsens with ε/H and with γ** from ε/H 0.2449 up, in $E_s$ and $d_{mean}$. The exception is Zalesak at
  γ/u_max 2, N = 6 and 7, where $d_{mean}$ (and at N = 6 also $E_s$) falls from ε/H 0.2449 to 0.6.
- **$E_s$ is a node count at even N.** At N = 6, 26 GLL nodes lie on Zalesak's boundary, against 5 at odd N: the
  slot top y = 0.85 is an element-centre row. The best cell's $E_s$ is 9.2e-5 <!-- src: sweep/pilots/pilot_N5.csv#line:zalesak_x0p2449_g0p1250 -->,
  1.8e-3 <!-- src: sweep/pilots/pilot_N6.csv#line:zalesak_x0p2449_g0p1250 -->, 7.5e-5 <!-- src: sweep/pilots/pilot_N7.csv#line:zalesak_x0p2449_g0p1250 -->.
  Compare across N with $d_{mean}$.
- **The drop's error is its initial condition's:** $d_{mean}$ is within 2 % of $d_{mean0}$ at ε/H ≥ 0.2449.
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
node is x86_64 (`Rostam/ARRHENIUS.md`). One root per N. Run its cells with `sbatch --array=0-27 --time=<limit>
arrhenius.slurm <root>`: 28 tasks of 4 cells, each task one case, so its four cells take about the same time. Then
`./run_sweep.sh manifest <root>` and `sbatch measure.slurm <root>`. The maps need kthviz (`../post/style.py`):
`measure.slurm` draws them if kthviz is on `KTHVIZ_PATH`; otherwise copy `results.csv` back and run
`./run_sweep.sh maps <root>` locally.

Run directories hold every frame. Keep them on scratch storage and copy only `manifest.csv`, `results.csv`,
`figs/`, `timing.txt`, `binaries.txt` and the `output/MANIFEST` files.
