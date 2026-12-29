# advecting_drop

A circular drop carried along the diagonal of the periodic unit square by a uniform flow, back at its start at
$t=\sqrt2$, with the CDI compression normal taken from the transported $\psi$. Not one of Saini's cases: it is the
second geometry of our $(\varepsilon/H,\gamma)$ pilot map, a smooth shape against Zalesak's corners, and it advects
across the element grid at 45°.

**Status: one return at $N=5$, $E_r$ $4.7\times10^{-5}$ <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p5.json#atT.E_r --> to $8.2\times10^{-5}$<!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p125.json#atT.E_r -->; at $H=1/50$, $\varepsilon=H/N$ our $E_r$
is 26 <!-- src: =b/a; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.E_r; b=advecting_drop/logs/saini/scores.json#dr50n3.E_r --> to 92 <!-- src: =b/a; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.E_r; b=advecting_drop/logs/saini/scores.json#dr50n5.E_r --> times below Saini's code.** Uniform advection is an isometry, so this case cannot show whether $\psi$
needs maintaining.

## 1. The problem

- **Drop:** radius 0.25 <!-- src: advecting_drop/advecting_drop.f90#line:rad = --> at the box centre.
- **Flow:** $(1,1)/\sqrt2$, unit speed along the diagonal, set once in `preprocess`; the fluid is frozen.
- **$\phi_0$** from the nearest of the nine periodic images' distances; $\psi_0$ is the inverse tanh map of $\phi_0$
  (`../METHOD.md` §3).

## 2. Configuration

<!-- results: labels=1 -->
| `.case` | $\varepsilon/H$ | $\gamma$ | $N$ | $\Delta t$ | $T$ |
|---|---|---|---|---|---|
| `drop_e0p2449_g0p125` | 0.2449 <!-- src: =e*50; e=advecting_drop/drop_e0p2449_g0p125.case#case.cdi.epsilon --> | 0.125 <!-- src: advecting_drop/drop_e0p2449_g0p125.case#case.cdi.gamma --> | 5 <!-- src: advecting_drop/drop_e0p2449_g0p125.case#case.numerics.polynomial_order --> | $4.91\times10^{-5}$ <!-- src: advecting_drop/drop_e0p2449_g0p125.case#case.time.timestep --> | 1.4142 <!-- src: advecting_drop/drop_e0p2449_g0p125.case#case.time.end_time --> |
| `drop_e0p2449_g0p5` | 0.2449 <!-- src: =e*50; e=advecting_drop/drop_e0p2449_g0p5.case#case.cdi.epsilon --> | 0.5 <!-- src: advecting_drop/drop_e0p2449_g0p5.case#case.cdi.gamma --> | 5 <!-- src: advecting_drop/drop_e0p2449_g0p5.case#case.numerics.polynomial_order --> | $4.91\times10^{-5}$ <!-- src: advecting_drop/drop_e0p2449_g0p5.case#case.time.timestep --> | 1.4142 <!-- src: advecting_drop/drop_e0p2449_g0p5.case#case.time.end_time --> |

- $H=1/50$, the Zalesak mesh. `svv_psi`: $N/2$, $c_0=0.1$. BDF3/EXT3. `reinitialize` false.
- $\lvert\mathbf u\rvert$ is uniform, so the local factor of `svv_psi` is 1 to round-off.
- A frame every 1.4142<!-- src: advecting_drop/drop_e0p2449_g0p5.case#case.fluid.output_value -->: at $t=0$ and $T$.

## 3. Results

At $T$, against the exact drop; worst violation over every frame (`../METHOD.md` §9).
"develop" is this branch. "v1.1.0" is the code before the in-plane compression normal (`../METHOD.md` §2), on Neko
v1.1.0. The in-plane normal changes $E_r$ and $E_s$ here by less than $10^{-12}$ relative: this case's $\phi$ and $\psi$
do not vary across the $z$-layers (layer-to-layer spread about $10^{-10}$), so $n_z$ was round-off.

<!-- results: labels=2 -->
| `.case` | metric | develop | v1.1.0 |
|---|---|---|---|
| `drop_e0p2449_g0p125` | $E_r$ | 8.20e-5 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p125.json#atT.E_r --> | 8.20e-5 <!-- src: logs/gate/envelope/scores/v110/drop_e0p2449_g0p125.json#atT.E_r --> |
| | $E_s$ | 1.36e-4 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p125.json#atT.E_s --> | 1.36e-4 <!-- src: logs/gate/envelope/scores/v110/drop_e0p2449_g0p125.json#atT.E_s --> |
| | $\lvert E_v\rvert$ | 2.24e-12 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p125.json#atT.E_v!abs --> | 2.24e-12 <!-- src: logs/gate/envelope/scores/v110/drop_e0p2449_g0p125.json#atT.E_v!abs --> |
| | worst violation | 3.57e-6 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p125.json#worst --> | 3.57e-6 <!-- src: logs/gate/envelope/scores/v110/drop_e0p2449_g0p125.json#worst --> |
| `drop_e0p2449_g0p5` | $E_r$ | 4.73e-5 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p5.json#atT.E_r --> | 4.73e-5 <!-- src: logs/gate/envelope/scores/v110/drop_e0p2449_g0p5.json#atT.E_r --> |
| | $E_s$ | 2.72e-4 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p5.json#atT.E_s --> | 2.72e-4 <!-- src: logs/gate/envelope/scores/v110/drop_e0p2449_g0p5.json#atT.E_s --> |
| | $\lvert E_v\rvert$ | 2.26e-12 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p5.json#atT.E_v!abs --> | 2.26e-12 <!-- src: logs/gate/envelope/scores/v110/drop_e0p2449_g0p5.json#atT.E_v!abs --> |
| | worst violation | 0 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p5.json#worst --> | 0 <!-- src: logs/gate/envelope/scores/v110/drop_e0p2449_g0p5.json#worst --> |

- **The map gives the exact-distance start.** The old branch's pilots started from the exact periodic distance. The
  shipped cells reproduce them: $E_r$ ratio 1.00003 <!-- src: =a/b; a=logs/gate/envelope/scores/v110/drop_e0p2449_g0p125.json#atT.E_r; b=logs/gate/refs/drop_pilot_g0p1250.json#E_r -->
  ($\gamma=0.125$) and 1.00006 <!-- src: =a/b; a=logs/gate/envelope/scores/v110/drop_e0p2449_g0p5.json#atT.E_r; b=logs/gate/refs/drop_pilot_g0p5000.json#E_r -->
  ($\gamma=0.5$), with the same $E_s$ and worst violation (`logs/gate/stageB/T0_APPENDIX.md`).
- The offset $\delta=e^{-25}$ makes this so (`../METHOD.md` §3). With the earlier $\delta=10^{-100}$, $\psi_0$ had a
  cliff where $\phi_0$ rounds to 1, and $E_r$ was 5 <!-- src: logs/t0_investigation/STAGE4.md#line:| 0.125 | ×5.14 --> to 21
  <!-- src: logs/t0_investigation/STAGE4.md#line:| 0.5 | ×21.2 --> times the pilots'.

### Against Saini's code

His fork has no drop case. His run is his Zalesak case with the drop's initial field, velocity, $\Delta t$ and output
changed; the solver, SVV ($c_0=1$, cutoff $N$), $\varepsilon=H/N$ and the periodic box are as shipped. Ours is the
shipped case at the same $H=1/50$, $N$ and $\varepsilon=H/N$. Both scored by `post/` at $t=\sqrt2$. His worst
violation is at $t=\sqrt2$ only; ours over every frame. His $E_v$ is from his log (his dumps are single precision).

<!-- results: labels=2 -->
| $N$ | run | $E_r$ | $E_s$ | $\lvert E_v\rvert$ | worst violation | $E_r$ ours/his |
|---|---|---|---|---|---|---|
| 3 | his code | 2.77e-2 <!-- src: advecting_drop/logs/saini/scores.json#dr50n3.E_r --> | 8.96e-4 <!-- src: advecting_drop/logs/saini/scores.json#dr50n3.E_s --> | 5.63e-14 <!-- src: advecting_drop/logs/saini/scores.json#dr50n3.logged.Volume!abs --> | 2.84e-2 <!-- src: advecting_drop/logs/saini/scores.json#dr50n3.worst_T --> | |
| | ours, $\gamma$ 0.125 | 1.08e-3 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.E_r --> | 0 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.E_s --> | 2.58e-12 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.E_v!abs --> | 1.46e-3 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.worst --> | 3.91e-2 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.E_r; b=advecting_drop/logs/saini/scores.json#dr50n3.E_r --> |
| | ours, $\gamma$ 0.5 | 3.86e-4 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p5.E_r --> | 0 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p5.E_s --> | 2.57e-12 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p5.E_v!abs --> | 0 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p5.worst --> | 1.39e-2 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p5.E_r; b=advecting_drop/logs/saini/scores.json#dr50n3.E_r --> |
| 5 | his code | 1.10e-2 <!-- src: advecting_drop/logs/saini/scores.json#dr50n5.E_r --> | 2.29e-4 <!-- src: advecting_drop/logs/saini/scores.json#dr50n5.E_s --> | 2.38e-13 <!-- src: advecting_drop/logs/saini/scores.json#dr50n5.logged.Volume!abs --> | 2.14e-2 <!-- src: advecting_drop/logs/saini/scores.json#dr50n5.worst_T --> | |
| | ours, $\gamma$ 0.125 | 2.19e-4 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p125.E_r --> | 2.04e-4 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p125.E_s --> | 2.25e-12 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p125.E_v!abs --> | 1.63e-4 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p125.worst --> | 1.99e-2 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p125.E_r; b=advecting_drop/logs/saini/scores.json#dr50n5.E_r --> |
| | ours, $\gamma$ 0.5 | 1.19e-4 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.E_r --> | 2.72e-4 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.E_s --> | 2.23e-12 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.E_v!abs --> | 2.85e-13 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.worst --> | 1.08e-2 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.E_r; b=advecting_drop/logs/saini/scores.json#dr50n5.E_r --> |
| 7 | his code | 4.59e-3 <!-- src: advecting_drop/logs/saini/scores.json#dr50n7.E_r --> | 1.86e-4 <!-- src: advecting_drop/logs/saini/scores.json#dr50n7.E_s --> | 9.57e-14 <!-- src: advecting_drop/logs/saini/scores.json#dr50n7.logged.Volume!abs --> | 9.30e-3 <!-- src: advecting_drop/logs/saini/scores.json#dr50n7.worst_T --> | |
| | ours, $\gamma$ 0.125 | 1.05e-4 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p125.E_r --> | 9.53e-6 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p125.E_s --> | 1.89e-12 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p125.E_v!abs --> | 1.14e-4 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p125.worst --> | 2.28e-2 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p125.E_r; b=advecting_drop/logs/saini/scores.json#dr50n7.E_r --> |
| | ours, $\gamma$ 0.5 | 6.86e-5 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p5.E_r --> | 0 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p5.E_s --> | 1.85e-12 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p5.E_v!abs --> | 4.57e-10 <!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p5.worst --> | 1.49e-2 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n7_g0p5.E_r; b=advecting_drop/logs/saini/scores.json#dr50n7.E_r --> |

- **$E_r$:** ours is 0.011 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.E_r; b=advecting_drop/logs/saini/scores.json#dr50n5.E_r --> to 0.039
  <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.E_r; b=advecting_drop/logs/saini/scores.json#dr50n3.E_r --> of his. The contours overlap at every $N$. The
  error lies across the interface, where his is one to two decades above ours, with a wiggle pattern
  (`evidence/drop_vs_saini.png`).
- **$E_s$** counts nodes on the wrong side of $\phi=\tfrac12$. It is 0 in three of our cells, and 0.89
  <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p125.E_s; b=advecting_drop/logs/saini/scores.json#dr50n5.E_s --> and 1.19 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.E_s; b=advecting_drop/logs/saini/scores.json#dr50n5.E_s -->
  of his at $N=5$.
- **Volume:** his $\lvert E_v\rvert$ is 9.4 <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n5_g0p5.E_v!abs; b=advecting_drop/logs/saini/scores.json#dr50n5.logged.Volume!abs --> to 46
  <!-- src: =a/b; a=advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.E_v!abs; b=advecting_drop/logs/saini/scores.json#dr50n3.logged.Volume!abs --> times below ours; both are round-off.
- **Boundedness:** his worst violation is $9.3\times10^{-3}$ <!-- src: advecting_drop/logs/saini/scores.json#dr50n7.worst_T --> to $2.8\times10^{-2}$<!-- src: advecting_drop/logs/saini/scores.json#dr50n3.worst_T -->; ours is at most $1.5\times10^{-3}$<!-- src: advecting_drop/logs/saini_cmp/scores.json#drop_h50_n3_g0p125.worst -->.

### The (ξ, γ/u_max) map (Arrhenius)

The sweep's full grid at H = 1/50: N = 3, 5 and 7, ξ from 0.5 to 3 in rungs ×1.35, γ/u_max from 1/32 to 2. Its 1e-6 edges are in `../sweep/README.md` § The grids on Arrhenius. Below is the lowest $E_r$ of the cells whose worst violation is ≤ 1e-6, one run per cell, at $T$; in every column it is the cell at ξ 3, the grid's top (`../logs/arrhenius/full_N<N>/results.csv`, figure `../logs/arrhenius/figs/best_bounded_Er.png`):

<!-- results: labels=1 -->
| γ/u_max | N = 3 | 5 | 7 |
|---|---|---|---|
| 1/32 | 4.92e-5 <!-- src: logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g0p03125,0,!pick=4 --> | 1.95e-6 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p03125,0,!pick=4 --> | 1.70e-7 <!-- src: logs/arrhenius/full_N7/results.csv#line:drop_x3p0000_g0p03125,0,!pick=4 --> |
| 1/16 | 3.47e-5 <!-- src: logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g0p06250,0,!pick=4 --> | 1.19e-6 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p06250,0,!pick=4 --> | 1.39e-7 <!-- src: logs/arrhenius/full_N7/results.csv#line:drop_x3p0000_g0p06250,0,!pick=4 --> |
| 1/8 | 2.66e-5 <!-- src: logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g0p12500,0,!pick=4 --> | 8.14e-7 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p12500,0,!pick=4 --> | 1.01e-7 <!-- src: logs/arrhenius/full_N7/results.csv#line:drop_x3p0000_g0p12500,0,!pick=4 --> |
| 1/4 | 2.10e-5 <!-- src: logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g0p25000,0,!pick=4 --> | 5.51e-7 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p25000,0,!pick=4 --> | 6.99e-8 <!-- src: logs/arrhenius/full_N7/results.csv#line:drop_x3p0000_g0p25000,0,!pick=4 --> |
| 1/2 | 1.75e-5 <!-- src: logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g0p50000,0,!pick=4 --> | 4.01e-7 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p50000,0,!pick=4 --> | 5.43e-8 <!-- src: logs/arrhenius/full_N7/results.csv#line:drop_x3p0000_g0p50000,0,!pick=4 --> |
| 1 | 1.62e-5 <!-- src: logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g1p00000,0,!pick=4 --> | 3.42e-7 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g1p00000,0,!pick=4 --> | 4.86e-8 <!-- src: logs/arrhenius/full_N7/results.csv#line:drop_x3p0000_g1p00000,0,!pick=4 --> |
| 2 | 1.58e-5 <!-- src: logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g2p00000,0,!pick=4 --> | 3.23e-7 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g2p00000,0,!pick=4 --> | 4.67e-8 <!-- src: logs/arrhenius/full_N7/results.csv#line:drop_x3p0000_g2p00000,0,!pick=4 --> |

- **It is always at the grid's largest ξ, 3, and still falling there.** At N = 5 and γ/u_max 1/8, $E_r$ falls 4.1 <!-- src: =a/b; a=logs/arrhenius/full_N5/results.csv#line:drop_x1p2245_g0p12500,0,!pick=4; b=logs/arrhenius/full_N5/results.csv#line:drop_x1p6510_g0p12500,0,!pick=4 --> to 5.3 <!-- src: =a/b; a=logs/arrhenius/full_N5/results.csv#line:drop_x2p2255_g0p12500,0,!pick=4; b=logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p12500,0,!pick=4 --> times per rung: 8.20e-5 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x1p2245_g0p12500,0,!pick=4 -->, 2.01e-5 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x1p6510_g0p12500,0,!pick=4 -->, 4.28e-6 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x2p2255_g0p12500,0,!pick=4 --> and 8.14e-7 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p12500,0,!pick=4 --> at ξ 1.2245, 1.6510, 2.2255 and 3.
- **These cells are bounded to round-off:** their worst is at most 1.2e-17 <!-- src: logs/arrhenius/full_N7/results.csv#line:drop_x3p0000_g0p03125,0,!pick=7 -->.
- **$E_r$ falls with γ/u_max,** 3.1 <!-- src: =a/b; a=logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g0p03125,0,!pick=4; b=logs/arrhenius/full_N3/results.csv#line:drop_x3p0000_g2p00000,0,!pick=4 --> to 6.0 <!-- src: =a/b; a=logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p03125,0,!pick=4; b=logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g2p00000,0,!pick=4 --> times from 1/32 to 2.
- **$E_r$ scores how well the profile at a given ε is carried, not how thin an interface should be.** It compares with the exact diffuse drop at the same ε, so a thicker, better-resolved profile scores better; $E_{sharp}$ ranks the other way (`../sweep/README.md` § Boundedness and shape together). Our reading: on the drop the map gives only a lower limit on ξ, and how thin to go above it is the application's choice.
- **The shipped cases are grid cells** (ξ 1.2245, γ/u_max 1/8 and 1/2), with the same $E_r$ to three digits: 8.20e-5 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x1p2245_g0p12500,0,!pick=4 --> and 4.73e-5 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x1p2245_g0p50000,0,!pick=4 -->. At γ/u_max 1/8 that cell is not bounded (5.9e-6 <!-- src: logs/arrhenius/full_N5/results.csv#line:drop_x1p2245_g0p12500,0,!pick=7 -->). At ξ 3, an interface 2.45 <!-- src: =a/b; a=logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p12500,0,!pick=2; b=logs/arrhenius/full_N5/results.csv#line:drop_x1p2245_g0p12500,0,!pick=2 --> times thicker, the same γ/u_max gives an $E_r$ 101 <!-- src: =a/b; a=logs/arrhenius/full_N5/results.csv#line:drop_x1p2245_g0p12500,0,!pick=4; b=logs/arrhenius/full_N5/results.csv#line:drop_x3p0000_g0p12500,0,!pick=4 --> times lower.
- The worst is from the every-100-steps log, over every step; §3's worst violation (3.57e-6 <!-- src: logs/gate/inplane/scores/drop_e0p2449_g0p125.json#worst --> for the same cell) is over the two frames only. The re-check with the every-step log (`../logs/arrhenius/edge_recheck/`) moved none of the drop's 21 edge cells (the lowest bounded rung of each column) above 1e-6; the ξ-3 cells of this table, except N = 3 at γ/u_max 1/32, were not rechecked.

## 4. Running

```bash
source ../env/setup-env-cuda.sh
./run.sh                        # both cells
./run.sh drop_e0p2449_g0p5      # one
```

On develop, on the GPU, a cell takes about 4 min<!-- src: =t/60; t=logs/gate/rerun_d25.log#line:drop_e0p2449_g0p125 dev rc=0 !pick=1 -->.

## Evidence

`visualize.ipynb` scores the shipped cases from their outputs and draws `evidence/drop_contours.png` (contours at $T$) and `evidence/drop_vs_saini.png` (against his code).
