# zalesak_disk: Saini §4.3 with Neko's CDI

The slotted disk in solid-body rotation for one turn, with the CDI compression normal taken from the transported
$\psi$. Saini's §4.3 geometry and flow; the cells are two of our $(\varepsilon/H,\gamma)$ pilot map's.

**Status: one turn at $N=5$, $E_r$ $3.6\times10^{-3}$ <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p125.json#atT.E_r --> and $5.3\times10^{-3}$<!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p5.json#atT.E_r -->, $\phi$ within $5.4\times10^{-11}$ <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p5.json#worst --> of
$[0,1]$; at $H=1/50$, $\varepsilon=H/N$ our $E_r$ is 0.086 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p125.E_r; b=zalesak_disk/logs/saini/scores.json#zs50n5.E_r --> to 0.24 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p5.E_r; b=zalesak_disk/logs/saini/scores.json#zs50n3.E_r --> of Saini's code.** Rigid rotation is an isometry,
so this case cannot show whether $\psi$ needs maintaining.

## 1. The problem

- **Geometry:** a disk of radius 0.15 <!-- src: zalesak_disk/zalesak_disk.f90#line:rad = --> at $(0.5,0.75)$ in $[0,1]^2$, with a slot of half-width 0.025 <!-- src: zalesak_disk/zalesak_disk.f90#line:slot_halfwidth = --> whose top is at
  $y=0.85$<!-- src: zalesak_disk/zalesak_disk.f90#line:slot_top = -->.
- **Flow:** $u=\pi(0.5-y)$, $v=\pi(x-0.5)$, one turn per $t=2$, set once in `preprocess`; the fluid is frozen.
- **$\phi_0$** from the slotted disk's signed distance (`slot_distance`); $\psi_0$ is the inverse tanh map of
  $\phi_0$ (`../METHOD.md` §3).
- **Saini §4.3** does not re-distance ("inactive for the Zalesak case", p. 21): he transports his phase field. The
  $\psi$ transport here uses his §4.5 distance settings.

## 2. Configuration

<!-- results: labels=1 -->
| `.case` | $\varepsilon/H$ | $\gamma$ | $N$ | $\Delta t$ | $T$ |
|---|---|---|---|---|---|
| `zalesak_e0p2449_g0p125` | 0.2449 <!-- src: =e*50; e=zalesak_disk/zalesak_e0p2449_g0p125.case#case.cdi.epsilon --> | 0.125 <!-- src: zalesak_disk/zalesak_e0p2449_g0p125.case#case.cdi.gamma --> | 5 <!-- src: zalesak_disk/zalesak_e0p2449_g0p125.case#case.numerics.polynomial_order --> | $2.5\times10^{-5}$ <!-- src: zalesak_disk/zalesak_e0p2449_g0p125.case#case.time.timestep --> | 2 <!-- src: zalesak_disk/zalesak_e0p2449_g0p125.case#case.time.end_time --> |
| `zalesak_e0p2449_g0p5` | 0.2449 <!-- src: =e*50; e=zalesak_disk/zalesak_e0p2449_g0p5.case#case.cdi.epsilon --> | 0.5 <!-- src: zalesak_disk/zalesak_e0p2449_g0p5.case#case.cdi.gamma --> | 5 <!-- src: zalesak_disk/zalesak_e0p2449_g0p5.case#case.numerics.polynomial_order --> | $2.5\times10^{-5}$ <!-- src: zalesak_disk/zalesak_e0p2449_g0p5.case#case.time.timestep --> | 2 <!-- src: zalesak_disk/zalesak_e0p2449_g0p5.case#case.time.end_time --> |

- $H=1/50$ (`genmeshbox 0 1 0 1 -0.1 0 50 50 1 .true. .true. .true.`, periodic).
- `svv_psi`: $N/2$, $c_0=0.1$, local $\lvert\mathbf u\rvert$. BDF3/EXT3. `reinitialize` false.
- A frame every 2<!-- src: zalesak_disk/zalesak_e0p2449_g0p125.case#case.fluid.output_value -->: at $t=0$ and $T$ (v1.1.0 adds one at $T+\Delta t$).
- **Against Saini §4.3:** his $\varepsilon/H$ is $(0.5\text{–}1.5)/N$, ten turns, $\Delta t=10^{-4}$ at $H=1/50$, BDF2,
  SVV $c_0=1$ on his phase field. These cells are not his; §3 runs his cells.

## 3. Results

At the frame nearest $T=2$, against the exact shape at that frame's time; worst violation over every frame
(`../METHOD.md` §9).
"develop" is this branch. "v1.1.0" is the code before the in-plane compression normal (`../METHOD.md` §2), on Neko
v1.1.0. The in-plane normal changes $E_r$ and $E_s$ here by less than $10^{-12}$ relative: this case's $\phi$ and $\psi$
do not vary across the $z$-layers (layer-to-layer spread about $10^{-10}$), so $n_z$ was round-off.

<!-- results: labels=2 -->
| `.case` | metric | develop | v1.1.0 |
|---|---|---|---|
| `zalesak_e0p2449_g0p125` | $E_r$ | 3.55e-3 <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p125.json#atT.E_r --> | 3.55e-3 <!-- src: logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p125.json#atT.E_r --> |
| | $E_s$ | 9.17e-5 <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p125.json#atT.E_s --> | 9.17e-5 <!-- src: logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p125.json#atT.E_s --> |
| | $\lvert E_v\rvert$ | 6.21e-12 <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p125.json#atT.E_v!abs --> | 6.21e-12 <!-- src: logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p125.json#atT.E_v!abs --> |
| | worst violation | 4.81e-11 <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p125.json#worst --> | 4.81e-11 <!-- src: logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p125.json#worst --> |
| `zalesak_e0p2449_g0p5` | $E_r$ | 5.31e-3 <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p5.json#atT.E_r --> | 5.31e-3 <!-- src: logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p5.json#atT.E_r --> |
| | $E_s$ | 4.29e-4 <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p5.json#atT.E_s --> | 4.29e-4 <!-- src: logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p5.json#atT.E_s --> |
| | $\lvert E_v\rvert$ | 6.22e-12 <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p5.json#atT.E_v!abs --> | 6.21e-12 <!-- src: logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p5.json#atT.E_v!abs --> |
| | worst violation | 5.42e-11 <!-- src: logs/gate/inplane/scores/zalesak_e0p2449_g0p5.json#worst --> | 5.42e-11 <!-- src: logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p5.json#worst --> |

**The same cells on the old branch** (the pilots: uniform $u_{\max}$ in `svv_psi`, $\psi_0$ the exact distance),
rescored by `post/`:

<!-- results: labels=1 -->
| $\gamma$ | $E_r$ | $E_s$ | worst violation |
|---|---|---|---|
| 0.125 | 3.99e-3 <!-- src: logs/gate/refs/zalesak_pilot_g0p1250.json#E_r --> | 9.17e-5 <!-- src: logs/gate/refs/zalesak_pilot_g0p1250.json#E_s --> | 1.2e-9 <!-- src: logs/gate/refs/zalesak_pilot_g0p1250.json#worst_frames --> |
| 0.5 | 5.59e-3 <!-- src: logs/gate/refs/zalesak_pilot_g0p5000.json#E_r --> | 5.14e-4 <!-- src: logs/gate/refs/zalesak_pilot_g0p5000.json#E_s --> | 3.0e-10 <!-- src: logs/gate/refs/zalesak_pilot_g0p5000.json#worst_frames --> |

- Two things changed at once: the local $\lvert\mathbf u\rvert$ factor and $\psi_0$ from the map. $E_r$ is 11 %
  <!-- src: =100*(1-a/b); a=logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p125.json#last.E_r; b=logs/gate/refs/zalesak_pilot_g0p1250.json#E_r --> and 5.1 %
  <!-- src: =100*(1-a/b); a=logs/gate/envelope/scores/v110/zalesak_e0p2449_g0p5.json#last.E_r; b=logs/gate/refs/zalesak_pilot_g0p5000.json#E_r --> lower, and the worst violation
  is lower too.
- **$\gamma$ is not neutral without strain:** $E_r$ and $E_s$ rise from $\gamma=0.125$ to 0.5. A rigid rotation's
  exact solution has no relaxation for the compression to do.

### Against Saini's code

His fork's `zalesak` case: his $\psi$ (our $\phi$) transported alone with SVV ($c_0=1$, cutoff $N$), BDF2,
$\Delta t=10^{-4}$, $\varepsilon=H/N$. Ours is the shipped case at the same $H=1/50$, $N$ and $\varepsilon=H/N$. Both
scored by `post/` at $t=2$. His logged $E_r$ equals our scoring of his dumps to 7 digits, so his §4.3 $E_r$ has the
printed denominator. His worst violation is at $t=2$ only; ours over every frame. His $E_v$ is from his log (his dumps
are single precision).

<!-- results: labels=2 -->
| $N$ | run | $E_r$ | $E_s$ | $\lvert E_v\rvert$ | worst violation | $E_r$ ours/his |
|---|---|---|---|---|---|---|
| 3 | his code | 8.31e-2 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n3.E_r --> | 1.38e-2 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n3.E_s --> | 3.42e-6 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n3.logged.Volume!abs --> | 4.52e-2 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n3.worst_t2 --> | |
| | ours, $\gamma$ 0.125 | 1.51e-2 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p125.E_r --> | 1.14e-2 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p125.E_s --> | 5.47e-12 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p125.E_v!abs --> | 6.31e-5 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p125.worst --> | 1.82e-1 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p125.E_r; b=zalesak_disk/logs/saini/scores.json#zs50n3.E_r --> |
| | ours, $\gamma$ 0.5 | 2.02e-2 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p5.E_r --> | 1.42e-2 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p5.E_s --> | 5.47e-12 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p5.E_v!abs --> | 2.20e-10 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p5.worst --> | 2.42e-1 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p5.E_r; b=zalesak_disk/logs/saini/scores.json#zs50n3.E_r --> |
| 5 | his code | 3.50e-2 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n5.E_r --> | 3.31e-4 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n5.E_s --> | 1.76e-8 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n5.logged.Volume!abs --> | 4.66e-2 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n5.worst_t2 --> | |
| | ours, $\gamma$ 0.125 | 3.00e-3 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p125.E_r --> | 9.17e-5 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p125.E_s --> | 6.32e-12 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p125.E_v!abs --> | 1.56e-5 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p125.worst --> | 8.59e-2 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p125.E_r; b=zalesak_disk/logs/saini/scores.json#zs50n5.E_r --> |
| | ours, $\gamma$ 0.5 | 4.06e-3 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p5.E_r --> | 4.29e-4 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p5.E_s --> | 6.33e-12 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p5.E_v!abs --> | 1.35e-12 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p5.worst --> | 1.16e-1 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p5.E_r; b=zalesak_disk/logs/saini/scores.json#zs50n5.E_r --> |
| 7 | his code | 1.55e-2 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n7.E_r --> | 3.66e-4 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n7.E_s --> | 2.95e-11 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n7.logged.Volume!abs --> | 1.93e-2 <!-- src: zalesak_disk/logs/saini/scores.json#zs50n7.worst_t2 --> | |
| | ours, $\gamma$ 0.125 | 1.37e-3 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p125.E_r --> | 6.13e-6 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p125.E_s --> | 6.25e-12 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p125.E_v!abs --> | 6.26e-5 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p125.worst --> | 8.86e-2 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p125.E_r; b=zalesak_disk/logs/saini/scores.json#zs50n7.E_r --> |
| | ours, $\gamma$ 0.5 | 1.53e-3 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p5.E_r --> | 2.73e-5 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p5.E_s --> | 6.26e-12 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p5.E_v!abs --> | 4.91e-15 <!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p5.worst --> | 9.89e-2 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p5.E_r; b=zalesak_disk/logs/saini/scores.json#zs50n7.E_r --> |

- **$E_r$:** ours is 0.086 to 0.24 of his. At $N=7$ his value is his Table 1's.
- **$E_s$:** from 0.017 <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n7_g0p125.E_s; b=zalesak_disk/logs/saini/scores.json#zs50n7.E_s --> of his ($N=7$) to 1.3
  <!-- src: =a/b; a=zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p5.E_s; b=zalesak_disk/logs/saini/scores.json#zs50n5.E_s --> ($N=5$, $\gamma=0.5$). Contours at $t=2$ and a zoom on the slot top:
  `evidence/zalesak_vs_saini.png`.
- **Volume:** ours is round-off, $6\times10^{-12}$<!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n5_g0p5.E_v!abs -->; his is $3.4\times10^{-6}$ <!-- src: zalesak_disk/logs/saini/scores.json#zs50n3.logged.Volume!abs --> at $N=3$. **Boundedness:** his worst
  violation is $1.9\times10^{-2}$ <!-- src: zalesak_disk/logs/saini/scores.json#zs50n7.worst_t2 --> to $4.7\times10^{-2}$<!-- src: zalesak_disk/logs/saini/scores.json#zs50n5.worst_t2 -->; ours is at most $6.3\times10^{-5}$<!-- src: zalesak_disk/logs/saini_cmp/scores.json#zalesak_h50_n3_g0p125.worst -->.

## 4. Limitations

- **One turn, one mesh.** Saini's §4.3 runs ten turns over three meshes and $N=3$–9; the comparison with his code
  covers one turn at $H=1/50$, $N=3$, 5, 7.
- **$E_s$ counts nodes at even $N$:** the slot top is an element-centre row, so at $N=6$ many GLL nodes lie on the
  exact boundary. Compare across $N$ by the contour's mean distance instead.

## 5. Running

```bash
source ../env/setup-env-cuda.sh
./run.sh                           # both cells
./run.sh zalesak_e0p2449_g0p125    # one
```

## Evidence

`visualize.ipynb` scores the shipped cases from their outputs and draws `evidence/zalesak_contours.png` (contours at $T$), `evidence/zalesak_vs_saini.png` (against his code) and
`evidence/zalesak_e0p2449_g0p125_phi.gif` ($\phi$ and $\log_{10}\lvert\phi-\phi_e\rvert$ over one turn).
