# rider_kothe: Saini §4.5 with Neko's CDI

A disk is stretched into a thin spiral filament by $t=4$, then the flow reverses and unwinds it to a disk at
$t=8$. It is the only case with strain, and the only one that maintains $\psi$: Saini's re-initialization every
0.5, in his configuration.

**Status: his $\psi$ configuration, with one difference at $t=0$.** $\psi_0$ is the inverse tanh map of $\phi_0$,
not his re-distancing build; the events after it are his. At $N=5$ our $E_r$ is 0.38 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_r --> to
1.02 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_r --> of his code's; $E_s$ converges more slowly than his under $h$-refinement except at $\beta\approx10$. At $N=4$ and 6 and
$H=1/128$ our $E_r$ is about half his and stays bounded; at $H=1/32$ these $N$ are unbounded, and $N=6$ at
$\gamma=0.5$ diverges at $H=1/32$ and 1/64.

## 1. The problem

$$u=\sin^2(\pi x)\sin(2\pi y)\cos(\pi t/T),\qquad v=-\sin(2\pi x)\sin^2(\pi y)\cos(\pi t/T),\qquad T=8$$

- A disk of radius 0.15 <!-- src: rider_kothe/rider_kothe.f90#line:rad = 0.15 --> at $(0.5,0.75)$ in the periodic
  unit square (his Eqs. 85–86). The error is quoted at $t=8$, when the disk is back.
- **The velocity is prescribed at $t_n$** in `preprocess`; the fluid is frozen.
- **$\Gamma$ follows the flow:** $\Gamma=\gamma u_{\max}|\cos(\pi t/T)|$. The compression reads it at $t_n$, the
  diffusion at $t_{n+1}$, so the equilibrium width holds through the reversal.

## 2. Configuration

Common to every `.case`: $\varepsilon/H=0.2$ <!-- src: =e*64; e=rider_kothe/rk_h64_g0p5.case#case.cdi.epsilon --> (his $\xi=1/N$), $N=5$<!-- src: rider_kothe/rk_h64_g0p5.case#case.numerics.polynomial_order -->, `time_order` 2 (BDF2, as his code). `case.cdi`:

| key | value | Saini |
|---|---|---|
| `svv_psi` | $N/2$, $c_0=0.1$, local $\lvert\mathbf u\rvert$, explicit | the same, implicit (pp. 7–8, p. 21) |
| `reinit.interval` | 0.5<!-- src: rider_kothe/rk_h64_g0p5.case#case.cdi.reinit.interval -->: events at $t=0.5,1,\dots$ | the same, also at $t=0$ |
| `redistancing.seed_scale` | 0.1 <!-- src: rider_kothe/rk_h64_g0p5.case#case.cdi.redistancing.seed_scale --> | $r_f$ (p. 9) |
| `redistancing.sign_width` | 0.25 <!-- src: rider_kothe/rk_h64_g0p5.case#case.cdi.redistancing.sign_width --> | his code |
| `redistancing.dtau` | $H/(N{+}1)$ at full precision | §3.4 (p. 12) |
| `redistancing.extent_h` | 25<!-- src: rider_kothe/rk_h64_g0p5.case#case.cdi.redistancing.extent_h -->: 150 <!-- src: =ceil(x*6 - 1e-9); x=rider_kothe/rk_h64_g0p5.case#case.cdi.redistancing.extent_h --> pseudo-steps per event | his code; $2.5H$ printed (p. 21) |
| `redistancing.svv` | $N/4$, $c_0=2$ | §4.5 (p. 21) |

<!-- results: labels=1 -->
| $H$ | $\Delta t$ | frames every | `.case` ($\gamma$) |
|---|---|---|---|
| 1/32 | $1.6\times10^{-4}$ <!-- src: rider_kothe/rk_h32_g0p5.case#case.time.timestep --> | 0.08 <!-- src: rider_kothe/rk_h32_g0p5.case#case.fluid.output_value --> | `rk_h32_g0p5`: the minutes-long check of re-initialization |
| 1/64 | $8\times10^{-5}$ <!-- src: rider_kothe/rk_h64_g0p5.case#case.time.timestep --> | 0.08 <!-- src: rider_kothe/rk_h64_g0p5.case#case.fluid.output_value --> | `rk_h64_g{0p5,1,0p25,0p1}` |
| 1/128 | $4.1\times10^{-5}$ <!-- src: rider_kothe/rk_h128_g0p5.case#case.time.timestep --> | 0.04 <!-- src: rider_kothe/rk_h128_g0p5.case#case.fluid.output_value --> | `rk_h128_g{0p5,1,0p25,0p05}` |

- $\Delta t$ is set by the compression limit at $\gamma=1$ (`../METHOD.md` §2); Saini's is
  $\{8,4,2\}\times10^{-4}$ (p. 21).
- $\gamma$ rows: 0.5 and 1 at every $H$; $\gamma\propto\varepsilon$ at $\beta=\gamma/(\pi\varepsilon)\approx51$
  (0.5, then 0.25) and $\approx10$ (0.1, then 0.05), Saini's average re-sharpening dose.

## 3. Results

At the frame nearest $t=8$; worst violation over every frame (`../METHOD.md` §9). "old $t=0$ build" is the old
branch's run of the same configuration with $\psi_0$ built by re-distancing, as Saini's, scored at its last frame
($T+\Delta t$); stage A shows the code after $t=0$ is the same.

<!-- results: labels=2 -->
| `.case` | run | $E_r$ | $E_s$ | $\lvert E_v\rvert$ | worst violation |
|---|---|---|---|---|---|
| `rk_h32_g0p5` | develop | 1.43e-1 <!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#atT.E_r --> | 5.76e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#atT.E_s --> | 4.92e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#atT.E_v!abs --> | 1.57e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#worst --> |
|  | old $t=0$ build | 1.46e-1 <!-- src: logs/gate/refs/rk_h32_g0p5.json#E_r_atT --> | 6.10e-2 <!-- src: logs/gate/refs/rk_h32_g0p5.json#E_s_atT --> | 5.87e-6 <!-- src: logs/gate/refs/rk_h32_g0p5.json#E_v_atT!abs --> | 3.63e-2 <!-- src: logs/gate/refs/rk_h32_g0p5.json#worst_frames --> |
| `rk_h64_g0p5` | develop | 2.65e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_r --> | 1.11e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_s --> | 4.79e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_v!abs --> | 6.31e-4 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#worst --> |
|  | old $t=0$ build | 2.68e-2 <!-- src: logs/gate/refs/rk_h64_g0p5.json#E_r_atT --> | 1.14e-2 <!-- src: logs/gate/refs/rk_h64_g0p5.json#E_s_atT --> | 4.64e-6 <!-- src: logs/gate/refs/rk_h64_g0p5.json#E_v_atT!abs --> | 9.68e-4 <!-- src: logs/gate/refs/rk_h64_g0p5.json#worst_frames --> |
| `rk_h64_g1` | develop | 4.18e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_r --> | 2.02e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_s --> | 2.81e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_v!abs --> | 7.38e-4 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g1.json#worst --> |
|  | old $t=0$ build | 3.79e-2 <!-- src: logs/gate/refs/rk_h64_g1.json#E_r_atT --> | 1.82e-2 <!-- src: logs/gate/refs/rk_h64_g1.json#E_s_atT --> | 4.28e-6 <!-- src: logs/gate/refs/rk_h64_g1.json#E_v_atT!abs --> | 9.22e-4 <!-- src: logs/gate/refs/rk_h64_g1.json#worst_frames --> |
| `rk_h64_g0p25` | develop | 1.76e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p25.json#atT.E_r --> | 8.08e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p25.json#atT.E_s --> | 7.28e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p25.json#atT.E_v!abs --> | 4.60e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p25.json#worst --> |
|  | old $t=0$ build | 1.77e-2 <!-- src: logs/gate/refs/rk_h64_g0p25.json#E_r_atT --> | 7.97e-3 <!-- src: logs/gate/refs/rk_h64_g0p25.json#E_s_atT --> | 7.18e-6 <!-- src: logs/gate/refs/rk_h64_g0p25.json#E_v_atT!abs --> | 2.86e-3 <!-- src: logs/gate/refs/rk_h64_g0p25.json#worst_frames --> |
| `rk_h64_g0p1` | develop | 1.95e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_r --> | 7.95e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_s --> | 4.74e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_v!abs --> | 7.14e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p1.json#worst --> |
|  | old $t=0$ build | 1.94e-2 <!-- src: logs/gate/refs/rk_h64_g0p1.json#E_r_atT --> | 7.52e-3 <!-- src: logs/gate/refs/rk_h64_g0p1.json#E_s_atT --> | 4.77e-6 <!-- src: logs/gate/refs/rk_h64_g0p1.json#E_v_atT!abs --> | 7.10e-3 <!-- src: logs/gate/refs/rk_h64_g0p1.json#worst_frames --> |

- **The $t=0$ map changes little.** Against the old build, both at the last frame (`logs/gate/stageB/T0_APPENDIX.md`):
  at $H=1/64$, $\gamma=0.5$, $E_r$ moves −1.4 % <!-- src: =100*(1-a/b); a=logs/gate/envelope/scores/v110/rk_h64_g0p5.json#last.E_r; b=logs/gate/refs/rk_h64_g0p5.json#E_r --> and $E_s$ −2.4 %<!-- src: =100*(1-a/b); a=logs/gate/envelope/scores/v110/rk_h64_g0p5.json#last.E_s; b=logs/gate/refs/rk_h64_g0p5.json#E_s -->, inside the repeat noise. Outside it: $\gamma=1$,
  $E_r$ +10.2 %<!-- src: =100*(a/b-1); a=logs/gate/stageB/scores/v110/rk_h64_g1.json#last.E_r; b=logs/gate/refs/rk_h64_g1.json#E_r -->, $E_s$ +9.4 %<!-- src: =100*(a/b-1); a=logs/gate/stageB/scores/v110/rk_h64_g1.json#last.E_s; b=logs/gate/refs/rk_h64_g1.json#E_s -->; and $E_s$ alone at $\gamma=0.1$, +4.9 %<!-- src: =100*(a/b-1); a=logs/gate/stageB/scores/v110/rk_h64_g0p1.json#last.E_s; b=logs/gate/refs/rk_h64_g0p1.json#E_s -->, and at $H=1/32$, −5.6 %<!-- src: =100*(1-a/b); a=logs/gate/envelope/scores/v110/rk_h32_g0p5.json#last.E_s; b=logs/gate/refs/rk_h32_g0p5.json#E_s -->.
- **Repeat noise.** Two repeats of the old $\gamma=1$ run with physically negligible changes ($\Delta t\times0.99875$,
  $r_f=0.1001$) gave $E_r$ 0.0407 <!-- src: logs/gate/refs/rk_h64_g1_rep_n1dt.json#E_r_atT --> and 0.0397 <!-- src: logs/gate/refs/rk_h64_g1_rep_n2rf.json#E_r_atT --> against 0.0379<!-- src: logs/gate/refs/rk_h64_g1.json#E_r_atT -->: about ±4 % in $E_r$ and ±3 % in $E_s$ about the mean of
  the three, up to 7.6 % <!-- src: =100*(a/b-1); a=logs/gate/refs/rk_h64_g1_rep_n1dt.json#E_r_atT; b=logs/gate/refs/rk_h64_g1.json#E_r_atT --> and 5.5 % <!-- src: =100*(a/b-1); a=logs/gate/refs/rk_h64_g1_rep_n1dt.json#E_s_atT; b=logs/gate/refs/rk_h64_g1.json#E_s_atT --> from the first run. Smaller differences are not results; $\gamma=1$'s is only just
  outside.
- **Boundedness:** the worst violation is lower than the old build's at $H=1/32$, and at $H=1/64$ for $\gamma=0.5$
  and 1. At $\gamma=0.25$ it is higher, at 0.1 the same.
- v1.1.0 runs of this code match develop inside the round-off band in every row here (`../METHOD.md` §8).

**$H=1/128$** runs on develop only: no v1.1.0 run of this code, so no round-off band. Against the old build, $E_r$ moves
−2.4 % <!-- src: =100*(1-a/b); a=logs/gate/stageB/scores/dev/rk_h128_g0p25.json#last.E_r; b=logs/gate/refs/rk_h128_g0p25.json#E_r --> to +1.5 %<!-- src: =100*(a/b-1); a=logs/gate/stageB/scores/dev/rk_h128_g1.json#last.E_r; b=logs/gate/refs/rk_h128_g1.json#E_r -->, $E_s$ −4.4 % <!-- src: =100*(1-a/b); a=logs/gate/stageB/scores/dev/rk_h128_g0p25.json#last.E_s; b=logs/gate/refs/rk_h128_g0p25.json#E_s --> to +1.6 %<!-- src: =100*(a/b-1); a=logs/gate/stageB/scores/dev/rk_h128_g1.json#last.E_s; b=logs/gate/refs/rk_h128_g1.json#E_s -->.

<!-- results: labels=2 -->
| `.case` | run | $E_r$ | $E_s$ | $\lvert E_v\rvert$ | worst violation |
|---|---|---|---|---|---|
| `rk_h128_g0p5` | develop | 5.75e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_r --> | 3.22e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_s --> | 1.63e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_v!abs --> | 1.04e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#worst --> |
| | old $t=0$ build | 5.75e-3 <!-- src: logs/gate/refs/rk_h128_g0p5.json#E_r_atT --> | 3.25e-3 <!-- src: logs/gate/refs/rk_h128_g0p5.json#E_s_atT --> | 1.62e-6 <!-- src: logs/gate/refs/rk_h128_g0p5.json#E_v_atT!abs --> | 1.04e-3 <!-- src: logs/gate/refs/rk_h128_g0p5.json#worst_frames --> |
| `rk_h128_g1` | develop | 8.65e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.E_r --> | 4.68e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.E_s --> | 4.23e-7 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.E_v!abs --> | 7.49e-4 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#worst --> |
| | old $t=0$ build | 8.52e-3 <!-- src: logs/gate/refs/rk_h128_g1.json#E_r_atT --> | 4.60e-3 <!-- src: logs/gate/refs/rk_h128_g1.json#E_s_atT --> | 3.50e-7 <!-- src: logs/gate/refs/rk_h128_g1.json#E_v_atT!abs --> | 9.31e-4 <!-- src: logs/gate/refs/rk_h128_g1.json#worst_frames --> |
| `rk_h128_g0p25` | develop | 4.56e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_r --> | 2.22e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_s --> | 5.02e-7 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_v!abs --> | 8.67e-4 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p25.json#worst --> |
| | old $t=0$ build | 4.67e-3 <!-- src: logs/gate/refs/rk_h128_g0p25.json#E_r_atT --> | 2.32e-3 <!-- src: logs/gate/refs/rk_h128_g0p25.json#E_s_atT --> | 5.87e-7 <!-- src: logs/gate/refs/rk_h128_g0p25.json#E_v_atT!abs --> | 8.33e-4 <!-- src: logs/gate/refs/rk_h128_g0p25.json#worst_frames --> |
| `rk_h128_g0p05` | develop | 5.91e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_r --> | 1.20e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_s --> | 2.42e-7 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_v!abs --> | 5.50e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p05.json#worst --> |
| | old $t=0$ build | 5.94e-3 <!-- src: logs/gate/refs/rk_h128_g0p05.json#E_r_atT --> | 1.23e-3 <!-- src: logs/gate/refs/rk_h128_g0p05.json#E_s_atT --> | 3.67e-7 <!-- src: logs/gate/refs/rk_h128_g0p05.json#E_v_atT!abs --> | 5.44e-3 <!-- src: logs/gate/refs/rk_h128_g0p05.json#worst_frames --> |

### Against Saini's code, $N=5$

His `circVortex` at $N=5$, $\varepsilon=H/N$ (his fork, `nandu90/Nek5000@nekLS`), his dumps every 0.5, rescored by
`post/` with our denominators; his own logs divide by the area outside the disk (`../METHOD.md` §9). Worst violation
over every frame: his 17<!-- src: logs/gate/saini/cv64n5.json#nframes -->, ours 101 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#nframes --> to 201<!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#nframes -->. Ours: develop, the rows above.

<!-- results: labels=2 -->
| $H$ | run | $E_r$ | $E_s$ | $\lvert E_v\rvert$ | worst violation | $E_r$ ours/his | $E_s$ ours/his |
|---|---|---|---|---|---|---|---|
| 1/32 | his code | 1.82e-1 <!-- src: logs/gate/validation/validation.json#rk.cv32n5.his.E_r --> | 6.17e-2 <!-- src: logs/gate/validation/validation.json#rk.cv32n5.his.E_s --> | 3.68e-5 <!-- src: logs/gate/validation/validation.json#rk.cv32n5.his.E_v!abs --> | 1.39e-1 <!-- src: logs/gate/validation/validation.json#rk.cv32n5.his.worst --> | | |
| | ours, $\gamma$ 0.5 | 1.43e-1 <!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#atT.E_r --> | 5.76e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#atT.E_s --> | 4.92e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#atT.E_v!abs --> | 1.57e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#worst --> | 7.84e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h32_g0p5.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv32n5.his.E_r --> | 9.33e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h32_g0p5.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv32n5.his.E_s --> |
| 1/64 | his code | 4.10e-2 <!-- src: logs/gate/validation/validation.json#rk.cv64n5.his.E_r --> | 1.21e-2 <!-- src: logs/gate/validation/validation.json#rk.cv64n5.his.E_s --> | 1.50e-6 <!-- src: logs/gate/validation/validation.json#rk.cv64n5.his.E_v!abs --> | 8.58e-2 <!-- src: logs/gate/validation/validation.json#rk.cv64n5.his.worst --> | | |
| | ours, $\gamma$ 1 | 4.18e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_r --> | 2.02e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_s --> | 2.81e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_v!abs --> | 7.38e-4 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g1.json#worst --> | 1.02e0 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_r --> | 1.67e0 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g1.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_s --> |
| | ours, $\gamma$ 0.5 | 2.65e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_r --> | 1.11e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_s --> | 4.79e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_v!abs --> | 6.31e-4 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#worst --> | 6.46e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_r --> | 9.21e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_s --> |
| | ours, $\gamma$ 0.25 | 1.76e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p25.json#atT.E_r --> | 8.08e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p25.json#atT.E_s --> | 7.28e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p25.json#atT.E_v!abs --> | 4.60e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p25.json#worst --> | 4.28e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p25.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_r --> | 6.69e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p25.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_s --> |
| | ours, $\gamma$ 0.1 | 1.95e-2 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_r --> | 7.95e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_s --> | 4.74e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_v!abs --> | 7.14e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p1.json#worst --> | 4.74e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_r --> | 6.58e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv64n5.his.E_s --> |
| 1/128 | his code | 1.19e-2 <!-- src: logs/gate/validation/validation.json#rk.cv128n5.his.E_r --> | 1.63e-3 <!-- src: logs/gate/validation/validation.json#rk.cv128n5.his.E_s --> | 1.91e-8 <!-- src: logs/gate/validation/validation.json#rk.cv128n5.his.E_v!abs --> | 4.79e-2 <!-- src: logs/gate/validation/validation.json#rk.cv128n5.his.worst --> | | |
| | ours, $\gamma$ 1 | 8.65e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.E_r --> | 4.68e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.E_s --> | 4.23e-7 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.E_v!abs --> | 7.49e-4 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#worst --> | 7.25e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_r --> | 2.87e0 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_s --> |
| | ours, $\gamma$ 0.5 | 5.75e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_r --> | 3.22e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_s --> | 1.63e-6 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_v!abs --> | 1.04e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p5.json#worst --> | 4.83e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_r --> | 1.97e0 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_s --> |
| | ours, $\gamma$ 0.25 | 4.56e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_r --> | 2.22e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_s --> | 5.02e-7 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_v!abs --> | 8.67e-4 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p25.json#worst --> | 3.82e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_r --> | 1.36e0 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g0p25.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_s --> |
| | ours, $\gamma$ 0.05 | 5.91e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_r --> | 1.20e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_s --> | 2.42e-7 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_v!abs --> | 5.50e-3 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g0p05.json#worst --> | 4.96e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_r; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_r --> | 7.33e-1 <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_s; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_s --> |

- **$E_r$** is below his in every cell but $H=1/64$, $\gamma=1$, where it is level.
- **$E_s$ converges more slowly than his** at fixed $\gamma$: from $H=1/64$ to 1/128 it falls 3.5× <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_s; b=logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_s --> at $\gamma=0.5$, his
  7.4×<!-- src: =a/b; a=logs/gate/validation/validation.json#rk.cv64n5.his.E_s; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_s -->. With $\gamma\propto\varepsilon$ at $\beta\approx10$ ($\gamma=0.1$, then 0.05) it falls 6.7× <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_s; b=logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_s --> and stays below his
  at both $H$ (`evidence/rk_beta10_vs_saini.png`).
- **Boundedness:** his worst violation is $4.8\times10^{-2}$ <!-- src: logs/gate/validation/validation.json#rk.cv128n5.his.worst --> to $0.14$<!-- src: logs/gate/validation/validation.json#rk.cv32n5.his.worst -->; ours at most $1.6\times10^{-2}$<!-- src: logs/gate/stageB/scores/dev/rk_h32_g0p5.json#worst -->.
- His code, run here, reproduces his paper's Table 3 ($H=1/128$, $N=3$: 1.966e-3
  <!-- src: e5275e4898d:examples/rider_kothe/README.md#line:1.966e-3 against --> against the printed 1.96e-3), so these
  rows are his method as published. Table 3 pairs $N=3$ with $N=7$; we run no cell there.

### Against Saini's code, $N=4$ and 6

His `circVortex` at $N=4$ and 6, scored as above. Ours: the shipped case with $N$, $\varepsilon=H/N$,
$\Delta\tau=H/(N+1)$ and $\gamma$ changed, $\Delta t$ as shipped (`logs/saini_cmp/run_ours.sh`), at $\gamma=0.5$ and at
$\gamma=32\varepsilon$, i.e. $\beta=32/\pi\approx10$, the rule of the $\beta\approx10$ rows above. Develop binaries of
`747749f3226`; worst violation over every frame.

<!-- results: labels=3 -->
| $H$ | $N$ | run | $E_r$ | $E_s$ | $\lvert E_v\rvert$ | worst violation | $E_r$ ours/his | $E_s$ ours/his |
|---|---|---|---|---|---|---|---|---|
| 1/32 | 4 | his code | 2.72e-1 <!-- src: logs/gate/saini/cv32n4.json#E_r --> | 9.62e-2 <!-- src: logs/gate/saini/cv32n4.json#E_s --> | 3.25e-4 <!-- src: logs/gate/saini/cv32n4.json#E_v!abs --> | 8.39e-2 <!-- src: logs/gate/validation/saini_worst.json#cv32n4.worst_frames --> | | |
| | | ours, $\gamma$ 0.25 | 3.68e-1 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_b10.E_r --> | 8.63e-2 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_b10.E_s --> | 1.16e-7 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_b10.E_v!abs --> | 3.70e-1 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_b10.worst --> | 1.35e0 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_b10.E_r; b=logs/gate/saini/cv32n4.json#E_r --> | 8.97e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_b10.E_s; b=logs/gate/saini/cv32n4.json#E_s --> |
| | | ours, $\gamma$ 0.5 | 2.34e-1 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_g0p5.E_r --> | 8.42e-2 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_g0p5.E_s --> | 7.76e-7 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_g0p5.E_v!abs --> | 5.54e-1 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_g0p5.worst --> | 8.62e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_g0p5.E_r; b=logs/gate/saini/cv32n4.json#E_r --> | 8.75e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_g0p5.E_s; b=logs/gate/saini/cv32n4.json#E_s --> |
| 1/32 | 6 | his code | 1.86e-1 <!-- src: logs/gate/saini/cv32n6.json#E_r --> | 5.02e-2 <!-- src: logs/gate/saini/cv32n6.json#E_s --> | 4.33e-5 <!-- src: logs/gate/saini/cv32n6.json#E_v!abs --> | 7.92e-2 <!-- src: logs/gate/validation/saini_worst.json#cv32n6.worst_frames --> | | |
| | | ours, $\gamma$ 0.1667 | 4.27e-1 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_b10.E_r --> | 9.19e-2 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_b10.E_s --> | 7.37e-6 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_b10.E_v!abs --> | 2.17e0 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_b10.worst --> | 2.30e0 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_b10.E_r; b=logs/gate/saini/cv32n6.json#E_r --> | 1.83e0 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_b10.E_s; b=logs/gate/saini/cv32n6.json#E_s --> |
| | | ours, $\gamma$ 0.5 | diverged at $t=6.87$ <!-- src: logs/gate/validation/VALIDATION.md#line:diverged at t = 6.87 !pick=-2 --> | | | 1.98e0 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_g0p5.worst --> | | |
| 1/64 | 4 | his code | 5.50e-2 <!-- src: logs/gate/saini/cv64n4.json#E_r --> | 1.56e-2 <!-- src: logs/gate/saini/cv64n4.json#E_s --> | 1.04e-5 <!-- src: logs/gate/saini/cv64n4.json#E_v!abs --> | 5.92e-2 <!-- src: logs/gate/validation/saini_worst.json#cv64n4.worst_frames --> | | |
| | | ours, $\gamma$ 0.125 | 2.69e-2 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_b10.E_r --> | 9.36e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_b10.E_s --> | 2.50e-6 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_b10.E_v!abs --> | 1.51e-2 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_b10.worst --> | 4.89e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_b10.E_r; b=logs/gate/saini/cv64n4.json#E_r --> | 6.00e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_b10.E_s; b=logs/gate/saini/cv64n4.json#E_s --> |
| | | ours, $\gamma$ 0.5 | 3.90e-2 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_g0p5.E_r --> | 2.03e-2 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_g0p5.E_s --> | 1.18e-6 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_g0p5.E_v!abs --> | 7.99e-5 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_g0p5.worst --> | 7.09e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_g0p5.E_r; b=logs/gate/saini/cv64n4.json#E_r --> | 1.30e0 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h64_n4_g0p5.E_s; b=logs/gate/saini/cv64n4.json#E_s --> |
| 1/64 | 6 | his code | 3.17e-2 <!-- src: logs/gate/saini/cv64n6.json#E_r --> | 7.46e-3 <!-- src: logs/gate/saini/cv64n6.json#E_s --> | 9.37e-7 <!-- src: logs/gate/saini/cv64n6.json#E_v!abs --> | 5.64e-2 <!-- src: logs/gate/validation/saini_worst.json#cv64n6.worst_frames --> | | |
| | | ours, $\gamma$ 0.08333 | 3.31e-2 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.E_r --> | 8.71e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.E_s --> | 4.27e-6 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.E_v!abs --> | 1.34e0 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.worst --> | 1.05e0 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.E_r; b=logs/gate/saini/cv64n6.json#E_r --> | 1.17e0 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.E_s; b=logs/gate/saini/cv64n6.json#E_s --> |
| | | ours, $\gamma$ 0.5 | diverged at $t=7.35$ <!-- src: logs/gate/validation/VALIDATION.md#line:diverged at t = 7.35 !pick=-2 --> | | | 1.18e0 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_g0p5.worst --> | | |
| 1/128 | 4 | his code | 1.60e-2 <!-- src: logs/gate/saini/cv128n4.json#E_r --> | 2.42e-3 <!-- src: logs/gate/saini/cv128n4.json#E_s --> | 3.25e-9 <!-- src: logs/gate/saini/cv128n4.json#E_v!abs --> | 4.93e-2 <!-- src: logs/gate/validation/saini_worst.json#cv128n4.worst_frames --> | | |
| | | ours, $\gamma$ 0.0625 | 7.44e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_b10.E_r --> | 1.39e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_b10.E_s --> | 1.37e-7 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_b10.E_v!abs --> | 3.49e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_b10.worst --> | 4.66e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_b10.E_r; b=logs/gate/saini/cv128n4.json#E_r --> | 5.75e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_b10.E_s; b=logs/gate/saini/cv128n4.json#E_s --> |
| | | ours, $\gamma$ 0.5 | 7.81e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_g0p5.E_r --> | 4.00e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_g0p5.E_s --> | 1.10e-6 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_g0p5.E_v!abs --> | 8.86e-4 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_g0p5.worst --> | 4.89e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_g0p5.E_r; b=logs/gate/saini/cv128n4.json#E_r --> | 1.65e0 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_g0p5.E_s; b=logs/gate/saini/cv128n4.json#E_s --> |
| 1/128 | 6 | his code | 9.88e-3 <!-- src: logs/gate/saini/cv128n6.json#E_r --> | 9.86e-4 <!-- src: logs/gate/saini/cv128n6.json#E_s --> | 1.23e-8 <!-- src: logs/gate/saini/cv128n6.json#E_v!abs --> | 5.21e-2 <!-- src: logs/gate/validation/saini_worst.json#cv128n6.worst_frames --> | | |
| | | ours, $\gamma$ 0.04167 | 4.77e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_b10.E_r --> | 8.43e-4 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_b10.E_s --> | 2.18e-7 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_b10.E_v!abs --> | 6.40e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_b10.worst --> | 4.83e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_b10.E_r; b=logs/gate/saini/cv128n6.json#E_r --> | 8.55e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_b10.E_s; b=logs/gate/saini/cv128n6.json#E_s --> |
| | | ours, $\gamma$ 0.5 | 6.53e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_g0p5.E_r --> | 3.18e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_g0p5.E_s --> | 1.00e-6 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_g0p5.E_v!abs --> | 3.36e-3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_g0p5.worst --> | 6.60e-1 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_g0p5.E_r; b=logs/gate/saini/cv128n6.json#E_r --> | 3.23e0 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_g0p5.E_s; b=logs/gate/saini/cv128n6.json#E_s --> |

- **$H=1/128$:** our $E_r$ is 0.47 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_b10.E_r; b=logs/gate/saini/cv128n4.json#E_r --> to 0.66 <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_g0p5.E_r; b=logs/gate/saini/cv128n6.json#E_r --> of his, and ours stays bounded: worst at most $6.4\times10^{-3}$<!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_b10.worst -->, his
  $4.9\times10^{-2}$ <!-- src: logs/gate/validation/saini_worst.json#cv128n4.worst_frames --> to $5.2\times10^{-2}$<!-- src: logs/gate/validation/saini_worst.json#cv128n6.worst_frames -->. $E_s$ is below his at $\beta=32/\pi$ and above at $\gamma=0.5$ (1.65× <!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n4_g0p5.E_s; b=logs/gate/saini/cv128n4.json#E_s --> and
  3.23×<!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_g0p5.E_s; b=logs/gate/saini/cv128n6.json#E_s -->), as at $N=5$.
- **$H=1/64$:** $N=4$ is below his $E_r$ at both $\gamma$. $N=6$ at $\beta=32/\pi$ is level with it (1.05×<!-- src: =a/b; a=rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.E_r; b=logs/gate/saini/cv64n6.json#E_r -->) but leaves
  $[0,1]$ by 1.3<!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.worst -->.
- **$H=1/32$:** every $N=4$ and 6 run leaves $[0,1]$ by more than his: 0.37 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_b10.worst --> to 2.2<!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_b10.worst -->. At $N=5$ only $\gamma=0.5$ stays
  bounded; $\gamma=0.2$ reaches 0.21<!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n5_b10.worst -->.
- **$N=6$ at $\gamma=0.5$ diverges** at $H=1/32$ and 1/64: $\phi$'s solve stops converging. Before that $\phi$
  overshoots, to 1.97 <!-- src: logs/gate/validation/VALIDATION.md#line:and 1.97 at t = 6.72 !pick=0 --> at $t=6.72$ at $H=1/32$, at nodes where
  $\psi/\varepsilon$ is +2 to +5, so $\psi$ implies $\phi\approx0.88$–0.99.
- **The $H=1/32$, $N=4$ undershoot** travels with the retracting tail, to $-0.55$
  <!-- src: logs/gate/STATUS.md#line:t = 7.92 !pick=3 !neg --> at $t=7.92$, where $\psi$ is $-5\varepsilon$ to $-10\varepsilon$ and
  $\phi$ should be below $10^{-3}$.
- In each of these, $\phi$ and $\psi$ disagree at the bad nodes. Not diagnosed (`../NEXT_SESSION.md` §3).
- `evidence/rk_vs_saini_contours.png` (the $\phi=0.5$ contours, diverged runs left out) and
  `evidence/rk_vs_saini_error.png` ($\lvert\phi-\phi_e\rvert$ against the distance from the disk): at $H=1/64$ and
  1/128 our error away from the interface is 1–4 decades below his,
  <!-- src: logs/gate/validation/VALIDATION.md#line:away from the interface is 1-4 decades below his !pick=1 !abs --> except at $H=1/64$, $N=6$.

### Convergence at fixed ξ (Arrhenius)

These cells come from the sweep's generator (`../sweep/gen_sweep.py ladder --case rk`), not from the shipped `.case` files:
- N = 5, ξ = 1.5625 (ε/H 0.3125), BDF2, φ's tolerance 1e-12; re-initialization as in §2 (`extent_h` 25H, every 0.5). The shipped cases differ in ε/H (0.2) and φ's tolerance (1e-6).
- One run per point, scored at T = 8.
- Records: `../logs/arrhenius/rk_conv/` and `../logs/arrhenius/rk_N5_H{32,128}/`.
- The worst comes from the every-100-steps log, a lower bound, except the γ/u_max 1/2 points at H = 1/32 and 1/96, which come from the every-step log. So the two worsts at H = 1/32 do not compare.

<!-- results: labels=1 -->
| $H$ | $E_r$, γ/u_max 1 | $E_s$, γ/u_max 1 | worst, γ/u_max 1 | $E_r$, γ/u_max 1/2 | $E_s$, γ/u_max 1/2 | worst, γ/u_max 1/2 |
|---|---|---|---|---|---|---|
| 1/32 | 0.201 <!-- src: logs/arrhenius/rk_N5_H32/results.csv#line:rk_x1p5625_g1p00000!pick=4 --> | 0.0668 <!-- src: logs/arrhenius/rk_N5_H32/results.csv#line:rk_x1p5625_g1p00000!pick=5 --> | 1.4e-8 <!-- src: logs/arrhenius/rk_N5_H32/results.csv#line:rk_x1p5625_g1p00000!pick=7 --> | 0.207 <!-- src: logs/arrhenius/rk_conv/h32_g05.csv#line:rk_x1p5625_g0p50000!pick=4 --> | 0.0672 <!-- src: logs/arrhenius/rk_conv/h32_g05.csv#line:rk_x1p5625_g0p50000!pick=5 --> | 1.1e-6 <!-- src: logs/arrhenius/rk_conv/h32_g05.csv#line:rk_x1p5625_g0p50000!pick=7 --> |
| 1/64 | 0.0504 <!-- src: logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=4 --> | 0.0243 <!-- src: logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=5 --> | 9.8e-12 <!-- src: logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=7 --> | 0.0490 <!-- src: logs/arrhenius/rk_conv/g64.csv#line:rk_x1p5625_g0p50000!pick=4 --> | 0.0210 <!-- src: logs/arrhenius/rk_conv/g64.csv#line:rk_x1p5625_g0p50000!pick=5 --> | 7.8e-8 <!-- src: logs/arrhenius/rk_conv/g64.csv#line:rk_x1p5625_g0p50000!pick=7 --> |
| 1/96 | 0.0200 <!-- src: logs/arrhenius/rk_conv/c96.csv#line:rk_x1p5625_g1p00000!pick=4 --> | 0.0109 <!-- src: logs/arrhenius/rk_conv/c96.csv#line:rk_x1p5625_g1p00000!pick=5 --> | 2.8e-11 <!-- src: logs/arrhenius/rk_conv/c96.csv#line:rk_x1p5625_g1p00000!pick=7 --> | 0.0161 <!-- src: logs/arrhenius/rk_conv/h96_g05.csv#line:rk_x1p5625_g0p50000!pick=4 --> | 0.00810 <!-- src: logs/arrhenius/rk_conv/h96_g05.csv#line:rk_x1p5625_g0p50000!pick=5 --> | 2.5e-7 <!-- src: logs/arrhenius/rk_conv/h96_g05.csv#line:rk_x1p5625_g0p50000!pick=7 --> |
| 1/128 | 0.0116 <!-- src: logs/arrhenius/rk_N5_H128/results.csv#line:rk_x1p5625_g1p00000!pick=4 --> | 0.00616 <!-- src: logs/arrhenius/rk_N5_H128/results.csv#line:rk_x1p5625_g1p00000!pick=5 --> | 3.1e-12 <!-- src: logs/arrhenius/rk_N5_H128/results.csv#line:rk_x1p5625_g1p00000!pick=7 --> | 0.00916 <!-- src: logs/arrhenius/rk_conv/c128.csv#line:rk_x1p5625_g0p50000!pick=4 --> | 0.00484 <!-- src: logs/arrhenius/rk_conv/c128.csv#line:rk_x1p5625_g0p50000!pick=5 --> | 1.8e-9 <!-- src: logs/arrhenius/rk_conv/c128.csv#line:rk_x1p5625_g0p50000!pick=7 --> |

- **Second order at fixed ξ.** From H = 1/64 to 1/128, $E_r$ falls with order 2.12 <!-- src: =log(a/b)/log(2); a=logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=4; b=logs/arrhenius/rk_N5_H128/results.csv#line:rk_x1p5625_g1p00000!pick=4 --> at γ/u_max 1, and with order 2.42 <!-- src: =log(a/b)/log(2); a=logs/arrhenius/rk_conv/g64.csv#line:rk_x1p5625_g0p50000!pick=4; b=logs/arrhenius/rk_conv/c128.csv#line:rk_x1p5625_g0p50000!pick=4 --> at 1/2. One pair of meshes per γ/u_max.
- **At fixed ε the width sets the error.** With ε held at H = 1/64's value (ξ 2.34 <!-- src: =a*96/64; a=logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=2 --> at H = 1/96 and 3.125 <!-- src: =a*2; a=logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=2 --> at 1/128), $E_r$ falls from 0.0504 <!-- src: logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=4 --> once and then levels off: 0.0235 <!-- src: logs/arrhenius/rk_conv/c96.csv#line:rk_x2p3438_g1p00000!pick=4 --> at H = 1/96 and 0.0233 <!-- src: logs/arrhenius/rk_conv/c128.csv#line:rk_x3p1250_g1p00000!pick=4 --> at 1/128.
- **γ/u_max 1/2 gains with refinement.** At H = 1/96 and 1/128 its $E_r$ is 19 % <!-- src: =100*(1-a/b); a=logs/arrhenius/rk_conv/h96_g05.csv#line:rk_x1p5625_g0p50000!pick=4; b=logs/arrhenius/rk_conv/c96.csv#line:rk_x1p5625_g1p00000!pick=4 --> and 21 % <!-- src: =100*(1-a/b); a=logs/arrhenius/rk_conv/c128.csv#line:rk_x1p5625_g0p50000!pick=4; b=logs/arrhenius/rk_N5_H128/results.csv#line:rk_x1p5625_g1p00000!pick=4 --> lower, its $E_s$ 26 % <!-- src: =100*(1-a/b); a=logs/arrhenius/rk_conv/h96_g05.csv#line:rk_x1p5625_g0p50000!pick=5; b=logs/arrhenius/rk_conv/c96.csv#line:rk_x1p5625_g1p00000!pick=5 --> and 21 % <!-- src: =100*(1-a/b); a=logs/arrhenius/rk_conv/c128.csv#line:rk_x1p5625_g0p50000!pick=5; b=logs/arrhenius/rk_N5_H128/results.csv#line:rk_x1p5625_g1p00000!pick=5 -->. At 1/64 its $E_r$ is level (2.8 % <!-- src: =100*(1-a/b); a=logs/arrhenius/rk_conv/g64.csv#line:rk_x1p5625_g0p50000!pick=4; b=logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=4 --> lower, inside the repeat noise) but its $E_s$ is 14 % <!-- src: =100*(1-a/b); a=logs/arrhenius/rk_conv/g64.csv#line:rk_x1p5625_g0p50000!pick=5; b=logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=5 --> lower. At 1/32 the two are level.
- **γ/u_max 1 stays the Rider–Kothe setting of this study** (the H = 1/64 cell chosen for it, and the animation). The rule written before the runs: γ/u_max 1/2 replaces it only if it is bounded and its $E_r$ is lower by more than the 6 % repeat noise at H = 1/64, 1/96 and 1/128 (`../logs/arrhenius/rk_conv/PREDICTIONS_half.txt`). It misses at 1/64. So this is the rule's decision, not a finding that γ/u_max 1 is better. The two settings use the same time step, so neither costs more.

### The z-variation at N = 7 and the re-distancing length

At N = 7 (ξ 1.4973, γ/u_max 1; the same generator and φ's tolerance 1e-12 as above), φ differs between the z-layers by t = 8. zspread is the largest difference in φ between the z-layers at one in-plane point:
- zspread 0.145 <!-- src: logs/arrhenius/zvar/A_base.zvl#line:field0.f00080 t 8.0000 phi!pick=1 --> at H = 1/32;
- zspread 0.034 <!-- src: logs/arrhenius/rk_N7/results.csv#line:rk_x1p4973_g1p00000!pick=8 --> at 1/64.

Records: `../logs/arrhenius/zvar/` (`RESULTS.md` there).

- **It is not a 3D instability.** A thicker box does not remove it. The layers act as separate 2D runs: two runs that differ only in φ's tolerance (1e-12 and 1e-14) drift apart in the plane about as fast as the layers of one run do. Re-distancing over `extent_h` 25H amplifies these round-off differences.
- **§4's z-spread of the shipped cases is a second source:** φ's tolerance 1e-6 there. Here it is 1e-12; at 1e-14 the variation comes later but does not go away (`../logs/arrhenius/zvar/RESULTS.md`).
- **A shorter `extent_h` removes it at N = 7 and lowers $E_r$:**

<!-- results: labels=2 -->
| $H$ | `extent_h` | zspread, t = 8 | $E_r$ | worst |
|---|---|---|---|---|
| 1/32 | 25 | 0.145 <!-- src: logs/arrhenius/zvar/A_base.zvl#line:field0.f00080 t 8.0000 phi!pick=1 --> | 0.225 <!-- src: logs/arrhenius/zvar/A_base.sc#line:t 8.0000 E_r!pick=1 --> | 6.4e-4 <!-- src: logs/arrhenius/zvar/worst_h32.txt#line:worst A_base!pick=0 --> |
| 1/32 | 10 | 5.4e-8 <!-- src: logs/arrhenius/zvar/F_ext10.zvl#line:field0.f00080 t 8.0000 phi!pick=1 --> | 0.113 <!-- src: logs/arrhenius/zvar/F_ext10.sc#line:t 8.0000 E_r!pick=1 --> | 8.7e-5 <!-- src: logs/arrhenius/zvar/worst_h32.txt#line:worst F_ext10!pick=0 --> |
| 1/32 | 5 | 2.8e-9 <!-- src: logs/arrhenius/zvar/D_ext5.zvl#line:field0.f00080 t 8.0000 phi!pick=1 --> | 0.0893 <!-- src: logs/arrhenius/zvar/D_ext5.sc#line:t 8.0000 E_r!pick=1 --> | 2.7e-4 <!-- src: logs/arrhenius/zvar/worst_h32.txt#line:worst D_ext5!pick=0 --> |
| 1/64 | 25 | 0.034 <!-- src: logs/arrhenius/rk_N7/results.csv#line:rk_x1p4973_g1p00000!pick=8 --> | 0.0436 <!-- src: logs/arrhenius/rk_N7/results.csv#line:rk_x1p4973_g1p00000!pick=4 --> | 6.8e-4 <!-- src: logs/arrhenius/rk_N7/results.csv#line:rk_x1p4973_g1p00000!pick=7 --> |
| 1/64 | 15 | 6.4e-6 <!-- src: logs/arrhenius/zvar/ext15_h64.zvl#line:field0.f00016 t 8.0000 phi!pick=1 --> | 0.0262 <!-- src: logs/arrhenius/zvar/ext15_h64.sc#line:t 8.0000 E_r!pick=1 --> | 2.0e-4 <!-- src: logs/arrhenius/zvar/worst_h64.txt#line:worst ext15_h64!pick=0 --> |
| 1/64 | 10 | 6.7e-8 <!-- src: logs/arrhenius/zvar/ext10_h64.zvl#line:field0.f00016 t 8.0000 phi!pick=1 --> | 0.0206 <!-- src: logs/arrhenius/zvar/ext10_h64.sc#line:t 8.0000 E_r!pick=1 --> | 2.9e-5 <!-- src: logs/arrhenius/zvar/worst_h64.txt#line:worst ext10_h64!pick=0 --> |
| 1/64 | 5 | 5.5e-8 <!-- src: logs/arrhenius/zvar/ext5_h64.zvl#line:field0.f00016 t 8.0000 phi!pick=1 --> | 0.0206 <!-- src: logs/arrhenius/zvar/ext5_h64.sc#line:t 8.0000 E_r!pick=1 --> | 3.8e-4 <!-- src: logs/arrhenius/zvar/worst_h64.txt#line:worst ext5_h64!pick=0 --> |

- **None of these runs is bounded** (worst from the every-100-steps log). The sweep's N = 7 edge at ξ 1.66 (`../sweep/README.md` § Rider–Kothe at other N) was measured on such z-varying runs.
- **At N = 5, without z-variation, a shorter `extent_h` gives no clear gain.** H = 1/64, ξ 1.5625, γ/u_max 1:
  - $E_r$ is 0.0487 <!-- src: logs/arrhenius/rk_conv/c64_ext10.csv#line:rk_x1p5625_g1p00000!pick=4 --> at 10H and 0.0541 <!-- src: logs/arrhenius/rk_conv/c64_ext5.csv#line:rk_x1p5625_g1p00000!pick=4 --> at 5H, against 0.0504 <!-- src: logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=4 --> at 25H: 3 % lower, then 7 % higher, just outside the 6 % repeat noise of the rule written before the runs (`../logs/arrhenius/rk_conv/PREDICTIONS_extent.txt`).
  - $E_s$ is 11 % <!-- src: =100*(1-a/b); a=logs/arrhenius/rk_conv/c64_ext10.csv#line:rk_x1p5625_g1p00000!pick=5; b=logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=5 --> lower at 10H.
  - Both shorter lengths add an overshoot spike after the first event, absent at 25H: worst 3.5e-8 <!-- src: logs/arrhenius/rk_conv/c64_ext10.csv#line:rk_x1p5625_g1p00000!pick=7 --> at 10H and 6.3e-7 <!-- src: logs/arrhenius/rk_conv/c64_ext5.csv#line:rk_x1p5625_g1p00000!pick=7 --> at 5H, against 9.8e-12 <!-- src: logs/arrhenius/rk_conv/w64.csv#line:rk_x1p5625_g1p00000!pick=7 -->.
- **`extent_h` 25H is Saini's code's value.** Changing it is a work item against that target, not a fix to take from these runs.

## 4. Limitations and open items

- **$N=6$ loses boundedness** and, at $\gamma=0.5$, diverges at $H=1/32$ and 1/64 (§3, the old branch's finding
  on this code). $H=1/32$ is unbounded at every $N$ but the shipped $N=5$, $\gamma=0.5$.
- **A re-initialization interval of 0.25 diverged** on the old branch
  (`git show e5275e4898d:examples/rider_kothe/README.md`, §3.5–3.8), inside his range. Not rechecked here.
- **$\phi$'s solver tolerance is $10^{-6}$** <!-- src: rider_kothe/rk_h64_g0p5.case#case.scalars.0.solver.absolute_tolerance -->
  absolute here, as in the old runs (Zalesak and the drop use $10^{-12}$). At that tolerance Jacobi CG stops after 2
  iterations and leaves a $z$-variation that the thin tail amplifies: $z$-spread 0.20
  <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.zspread --> at $t=8$, $H=1/64$, $\gamma=0.5$. Tightening it
  changes a committed `.case`: the user's call.
- **A weak pull trades boundedness for shape:** at $H=1/64$, $\gamma=0.25$ and 0.1 give the lowest $E_r$ and $E_s$,
  with a worst violation 7× <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p25.json#worst; b=logs/gate/stageB/scores/dev/rk_h64_g0p5.json#worst --> and
  11× <!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p1.json#worst; b=logs/gate/stageB/scores/dev/rk_h64_g0p5.json#worst --> the $\gamma=0.5$ value.
- **The reseed's far-field floor:** an event's $\psi$ levels off at about $\pm47\varepsilon$
  <!-- src: logs/t0_investigation/STAGE1.md#line:Measured: 34.73ε and 47.32ε !last --> at $H=1/128$ ($\pm35\varepsilon$
  <!-- src: logs/t0_investigation/STAGE1.md#line:Measured: 34.73ε and 47.32ε !pick=-2 --> at 1/64), where $\nabla\psi=0$ and the
  normal is the gradient floor's. No run here diverged; the far field was probed only at $H=1/128$, $\gamma=1$, to
  $t=2.4$ (`logs/t0_investigation/STAGE3.md`).
- **The thin tail:** where the filament is thinner than about $2\varepsilon$, $\phi$ has no 0.5 contour, and no
  reseed can rebuild $\psi$ there.

## 5. Running

```bash
source ../env/setup-env-cuda.sh
./run.sh rk_h32_g0p5          # the short check
```

- `rk_h32_g0p5` runs 16 events<!-- src: logs/gate/STATUS.md#line:`rk_h32` in full: 101 frames, 16 events -->. On develop on an RTX 3090 it takes about 3 min<!-- src: =t/60; t=logs/gate/rerun_d25.log#line:rk_h32_g0p5 dev rc=0 !pick=1 -->, an $H=1/64$ row about 20 min<!-- src: =t/60; t=logs/gate/rerun_d25.log#line:rk_h64_g0p5 dev rc=0 !pick=1 -->, an
  $H=1/128$ row about 2.5 h<!-- src: =t/3600; t=logs/gate/rerun_d25.log#line:rk_h128_g0p5 dev rc=0 !pick=1 -->.
- `grep -A3 -E '^ *reinit event' logs/<name>.log` lists the events, each followed by band
  $\lvert\nabla\psi\rvert$ before and after and how far it moved the normal.

## 6. Evidence

`visualize.ipynb` scores the shipped rows and draws the figures this code made: `evidence/rk_contours_t8.png`
(contours at $t=8$), `evidence/rk_beta10_vs_saini.png` ($\beta\approx10$ against his code over $H$),
`evidence/rk_h128_g0p05_phi.gif`, and against his code at $N=4$–6: `evidence/rk_vs_saini_contours.png`,
`evidence/rk_vs_saini_error.png`. The `rider_saini45_*` and `rider_gamma_*` figures are copied from the old branch
and show the **old $t=0$ build** (`evidence/SOURCES.md`).
