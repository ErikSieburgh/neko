# redistance_circles: Saini §4.4

The re-distancing equation alone, relaxing a skewed initial condition toward the signed distance to two
intersecting circles (Saini & Tomboulides, JCP 2026, §4.4), against his Table 2. No flow, no phase field.

**Status: reproduces his Table 2** to within 2.2% in all four cells, two of them within 0.02%.

## 1. The problem

$$\frac{\partial\psi}{\partial\tau}+\mathbf w\cdot\nabla\psi=\operatorname{sgn}(\psi)+S_{vv}(\psi),\qquad
\mathbf w=\operatorname{sgn}(\psi)\,\mathbf n,\qquad\operatorname{sgn}(\psi)=\tanh\frac{\psi}{2w_s}$$

| | |
|---|---|
| domain | $[-2,2]^2$, one element thick in $z$, walls on all four sides, natural (zero Neumann) BC |
| exact solution, Eq. (83) | distance to two circles, $r=1$, centres $(\pm0.7,0)$, negative inside (`circle_distance`) |
| initial condition, Eq. (83) | $\psi_0=((x-1)^2+(y-1)^2+0.1)\,\psi_e$ (`skewed_ic`) |
| metric, Eq. (84) | $E_r=\int\lvert\psi-\psi_e\rvert/\int\psi_e$ at $\tau=6$ (`error_report`, `post/norms.py`) |

- The whole solve runs in the `initialize` hook. The scalar `psi` only holds the field for output.
- The case runs one time step ($\Delta t=10^{-6}$<!-- src: redistance_circles/circles_h10_n3.case#case.time.timestep -->). Its only frame is the $t=0$ one, which holds $\psi$ at $\tau=6$.
- $\psi$ is Saini's $\phi$ (`../METHOD.md` §1).

## 2. Configuration

Every `case.cdi.redistancing` key is in the four `.case` files, which are Table 2's cells.

| item | value | source |
|---|---|---|
| meshes | $H=1/5$, $1/10$, $1/20$: `genmeshbox` with 20, 40, 80 elements per side (`run.sh`) | §4.4 |
| cells | $(H,N)$ = $(1/10,3)$, $(1/5,7)$, $(1/10,7)$, $(1/20,3)$ | Table 2 |
| $\Delta\tau$, $\tau$ | $5\times10^{-4}$<!-- src: redistance_circles/circles_h10_n3.case#case.cdi.redistancing.dtau -->, 6<!-- src: redistance_circles/circles_h10_n3.case#case.cdi.redistancing.tau_end -->: 12000 <!-- src: =t/d; t=redistance_circles/circles_h10_n3.case#case.cdi.redistancing.tau_end; d=redistance_circles/circles_h10_n3.case#case.cdi.redistancing.dtau --> pseudo-steps | p. 19 |
| SVV | $N/6$<!-- src: redistance_circles/circles_h10_n3.case#case.cdi.redistancing.svv.nsvv_ratio -->, $c_0=2$<!-- src: redistance_circles/circles_h10_n3.case#case.cdi.redistancing.svv.c0 -->, the printed Eq. (31), $\lvert\mathbf c\rvert=1$ | p. 19 |
| sign width $w_s$ | 0.25<!-- src: redistance_circles/circles_h10_n3.case#case.cdi.redistancing.sign_width -->, fixed | his `signls`; not printed |
| $\mathbf C(\mathbf w)\psi$ | dealiased, $\lfloor3(N+1)/2\rfloor$ points | his code; not printed |
| sign guard | a node whose $\psi^n$ disagrees in sign with $\psi_0$ keeps $\psi^n$ | his `constrainTLSR`; not printed |
| scheme | BDF2/EXT2, BDF1 on step 1, $\mathbf D_\mu$ from $\psi^n$ | Eqs. (34)–(35); BDF1 and the level of $\mathbf D_\mu$ not printed |
| BC | zero Neumann | his email |

- **The 0.25 is intentional**, and Saini recommends it in general (his email). It is not the phase-field
  $\varepsilon$ that Eq. (46) prints.
- The solver is `../common/psi_cdi.f90`'s `redistance`, shared with Rider–Kothe's events (`../METHOD.md` §5).

## 3. Results

$E_r(\tau=6)$. "Saini" is his public case's `plot.py`, the values behind Table 2 and Fig. 12. "v1.1.0" is this
code on Neko v1.1.0, equal bit for bit to the old branch's reference frames (`../METHOD.md` §8); "develop" is this
branch.

<!-- results: labels=1 -->
| cell | develop | v1.1.0 | Saini | v1.1.0 / Saini |
|---|---|---|---|---|
| $H=1/10$, $N=3$ | 6.6156e-3 <!-- src: logs/gate/stageB/scores/dev/circles_h10_n3.json#E_r_distance --> | 6.6156e-3 <!-- src: logs/gate/envelope/scores/v110/circles_h10_n3.json#E_r_distance --> | 6.7613e-3 <!-- src: e5275e4898d:examples/redistance_circles/README.md#line:6.7613e-3 --> | 0.978 <!-- src: =a/b; a=logs/gate/envelope/scores/v110/circles_h10_n3.json#E_r_distance; b=e5275e4898d:examples/redistance_circles/README.md#line:6.7613e-3 !pick=-3 -->|
| $H=1/5$, $N=7$ | 3.8735e-3 <!-- src: logs/gate/stageB/scores/dev/circles_h5_n7.json#E_r_distance --> | 3.8735e-3 <!-- src: logs/gate/envelope/scores/v110/circles_h5_n7.json#E_r_distance --> | 3.8735e-3 <!-- src: e5275e4898d:examples/redistance_circles/README.md#line:3.8735e-3 --> | 1.000 <!-- src: =a/b; a=logs/gate/envelope/scores/v110/circles_h5_n7.json#E_r_distance; b=e5275e4898d:examples/redistance_circles/README.md#line:3.8735e-3 !pick=-3 -->|
| $H=1/10$, $N=7$ | 1.3486e-3 <!-- src: logs/gate/stageB/scores/dev/circles_h10_n7.json#E_r_distance --> | 1.3486e-3 <!-- src: logs/gate/envelope/scores/v110/circles_h10_n7.json#E_r_distance --> | 1.3484e-3 <!-- src: e5275e4898d:examples/redistance_circles/README.md#line:1.3484e-3 --> | 1.000 <!-- src: =a/b; a=logs/gate/envelope/scores/v110/circles_h10_n7.json#E_r_distance; b=e5275e4898d:examples/redistance_circles/README.md#line:1.3484e-3 !pick=-3 -->|
| $H=1/20$, $N=3$ | 1.8784e-3 <!-- src: logs/gate/stageB/scores/dev/circles_h20_n3.json#E_r_distance --> | 1.8784e-3 <!-- src: logs/gate/envelope/scores/v110/circles_h20_n3.json#E_r_distance --> | 1.8575e-3 <!-- src: e5275e4898d:examples/redistance_circles/README.md#line:1.8575e-3 --> | 1.011 <!-- src: =a/b; a=logs/gate/envelope/scores/v110/circles_h20_n3.json#E_r_distance; b=e5275e4898d:examples/redistance_circles/README.md#line:1.8575e-3 !pick=-3 -->|

- **The rest of his Fig. 12 grid** ($H=1/5$–$1/20$, $N=3$–8) is not shipped. On the old branch, with the same
  solver, 16 of its 18 cells matched; $H=1/5$ at $N=4$ and $N=8$ failed (`git show e5275e4898d:examples/redistance_circles/README.md`, §4).
- **$\tau=6$ is not steady**, in his code or ours: $E_r$ has a minimum between $\tau\approx5$ and 6 and grows after.
  From $\tau=6$ to 24 his code's $E_r$ rises 1.9× <!-- src: e5275e4898d:examples/redistance_circles/README.md#line:rises 1.9 -->
  at $H=1/10$, $N=3$ (old branch, §4).

## 4. Limitations

- **Round-off decides some low-$N$ cells.** Dealiasing lets zero-set nodes move, and the guard then freezes nodes
  by the sign of $\psi_0$ there, which is about $\pm10^{-15}$. Our mesh generator and his differ at that level.
  - $H=1/10$, $N=3$ is 2.2% low for that reason: started from his $\psi_0$ on the zero-set nodes, our code gives
    his value (old branch, §5).
  - On our mesh $H=1/5$ fails at $N=4$ and $N=8$, and $H=1/10$, $N=7$ blows up after $\tau\approx8.2$<!-- src: e5275e4898d:examples/redistance_circles/README.md#line:fails at $\tau\approx8.2$ -->, past the paper's
    $\tau=6$.
- **The field drifts.** Every signed distance is a steady state of Eq. (44), so nothing restores the interface's
  position; the SVV beside the zero set moves it slowly. Dealiasing makes even a straight line drift; test V4
  measures that drift falling with $N$ (`../METHOD.md` §8).

## 5. Running

```bash
source ../env/setup-env-cuda.sh
./run.sh                      # the four cells
./run.sh circles_h10_n3       # one cell
```

- On develop, on the GPU: 39 s <!-- src: logs/gate/stageB/chain.log#line:circles_h10_n3 dev rc=0 --> for
  $H=1/10$, $N=3$ and 77 s <!-- src: logs/gate/stageB/chain.log#line:circles_h5_n7 dev rc=0 --> for $H=1/5$, $N=7$.
- The run log has $E_r$ every 500 <!-- src: redistance_circles/redistance_circles.f90#line:REPORT_EVERY = -->
  pseudo-steps: `grep -E '^ *E_r tau=' logs/<name>.log`.

## 6. Evidence

`visualize.ipynb` scores the four cells and draws `evidence/circles_error_maps.png` ($\lvert e\rvert$ at $\tau=6$).
Copied from the old branch, whose code stage A matches bit for bit (`evidence/SOURCES.md`):
- `fig11_ic_and_exact.png`: his Fig. 11, the initial condition and the exact solution.
- `fig12_error_decay.png`: his Fig. 12, $E_r(6)$ against $N$ and $H$, his dashed.
- `fig13_error_maps.png`, `fig13_vs_saini.png`: his Fig. 13, $\lvert e\rvert$ at $N=8$. The $H=1/5$ panel is the
  run started from his $\psi_0$ on the zero-set nodes.
- `er_vs_tau.png`: $E_r(\tau)$ to 24 in the Table 2 cells, against his code.

His raster figures are not reproduced (CC BY-NC-ND).
