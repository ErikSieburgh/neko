# advecting_slab_1d

A tanh slab carried by a uniform flow through a periodic 1D domain for twenty flow-throughs, under Neko's CDI with
the $\psi$ normal. It is the cheap regression case for the module, and its user file also runs the verification
cases V1 and V2 (`../METHOD.md` §8).

**Status: $E_r$ $7\times10^{-6}$ <!-- src: logs/gate/inplane/scores/slab_e0p15_g1.json#atT.E_r --> to
$6\times10^{-5}$ <!-- src: logs/gate/inplane/scores/slab_e0p10_g1.json#atT.E_r --> after twenty flow-throughs;
bounded to round-off at $\varepsilon/H=0.15$.** Uniform advection is an isometry, so this case cannot show whether
$\psi$ needs maintaining.

## 1. The problem

- **Domain:** $[0,1]$, periodic, 10 elements (`genmeshbox 0 1 0 0.1 0 0.1 10 1 1 .true. .true. .true.`), one
  element in $y$ and $z$. Every operator acts along $x$ only (`ndir` 1).
- **Slab:** half-width 0.2 <!-- src: advecting_slab_1d/advecting_slab_1d.f90#line:slab_halfwidth = --> about $x=0.5$;
  $\phi_0=\tfrac12(1+\tanh(d/2\varepsilon))$, with a logistic tail where the tanh saturates to exactly 0 or 1, so
  the compression flux $\phi(1-\phi)$ stays positive.
- **Flow:** $u=1$<!-- src: advecting_slab_1d/advecting_slab_1d.f90#line:u_adv = -->, set by the uniform fluid initial condition; the fluid is frozen.
- **Saini §4.2** uses the same mesh, $N$ and $\Delta t$ for a 1D profile of discontinuities, with no $E_r$. Here it
  is a CDI slab.
- **The normal** in 1D is $\operatorname{sign}(\partial_x\psi)$: only $\psi$'s zero set matters.

## 2. Configuration

<!-- results: labels=1 -->
| `.case` | $\varepsilon/H$ | $\gamma$ | $N$ | $\Delta t$ | $T$ |
|---|---|---|---|---|---|
| `slab_e0p10_g1` | 0.10 <!-- src: =e/0.1; e=advecting_slab_1d/slab_e0p10_g1.case#case.cdi.epsilon --> | 1 <!-- src: advecting_slab_1d/slab_e0p10_g1.case#case.cdi.gamma --> | 10 <!-- src: advecting_slab_1d/slab_e0p10_g1.case#case.numerics.polynomial_order --> | $10^{-4}$ <!-- src: advecting_slab_1d/slab_e0p10_g1.case#case.time.timestep --> | 20 <!-- src: advecting_slab_1d/slab_e0p10_g1.case#case.time.end_time --> |
| `slab_e0p15_g1` | 0.15 <!-- src: =e/0.1; e=advecting_slab_1d/slab_e0p15_g1.case#case.cdi.epsilon --> | 1 <!-- src: advecting_slab_1d/slab_e0p15_g1.case#case.cdi.gamma --> | 10 <!-- src: advecting_slab_1d/slab_e0p15_g1.case#case.numerics.polynomial_order --> | $10^{-4}$ <!-- src: advecting_slab_1d/slab_e0p15_g1.case#case.time.timestep --> | 20 <!-- src: advecting_slab_1d/slab_e0p15_g1.case#case.time.end_time --> |
| `slab_e0p15_g0p25` | 0.15 <!-- src: =e/0.1; e=advecting_slab_1d/slab_e0p15_g0p25.case#case.cdi.epsilon --> | 0.25 <!-- src: advecting_slab_1d/slab_e0p15_g0p25.case#case.cdi.gamma --> | 10 <!-- src: advecting_slab_1d/slab_e0p15_g0p25.case#case.numerics.polynomial_order --> | $10^{-4}$ <!-- src: advecting_slab_1d/slab_e0p15_g0p25.case#case.time.timestep --> | 20 <!-- src: advecting_slab_1d/slab_e0p15_g0p25.case#case.time.end_time --> |

- $H=0.1$, so $H/N=0.01$.
- `svv_psi`: $N/2$, $c_0=0.1$; BDF3/EXT3; `reinitialize` false. $\psi$ at $t=0$ is the inverse tanh map of $\phi$.
- Frames every 0.05<!-- src: advecting_slab_1d/slab_e0p10_g1.case#case.fluid.output_value -->.

## 3. Results

At the frame nearest $T=20$, against the exact slab at that frame's time; worst violation over every frame
(`../METHOD.md` §9). "develop" is this branch. "v1.1.0" is the code before the in-plane compression normal
(`../METHOD.md` §2), on Neko v1.1.0. The in-plane normal moves no printed digit here except $\lvert E_v\rvert$.

<!-- results: labels=2 -->
| `.case` | metric | develop | v1.1.0 |
|---|---|---|---|
| `slab_e0p10_g1` | $E_r$ | 5.99e-5 <!-- src: logs/gate/inplane/scores/slab_e0p10_g1.json#atT.E_r --> | 5.99e-5 <!-- src: logs/gate/envelope/scores/v110/slab_e0p10_g1.json#atT.E_r --> |
| | $\lvert E_v\rvert$ | 6.84e-12 <!-- src: logs/gate/inplane/scores/slab_e0p10_g1.json#atT.E_v!abs --> | 2.28e-9 <!-- src: logs/gate/envelope/scores/v110/slab_e0p10_g1.json#atT.E_v!abs --> |
| | worst violation | 4.20e-13 <!-- src: logs/gate/inplane/scores/slab_e0p10_g1.json#worst --> | 1.19e-10 <!-- src: logs/gate/envelope/scores/v110/slab_e0p10_g1.json#worst --> |
| `slab_e0p15_g1` | $E_r$ | 6.51e-6 <!-- src: logs/gate/inplane/scores/slab_e0p15_g1.json#atT.E_r --> | 6.51e-6 <!-- src: logs/gate/envelope/scores/v110/slab_e0p15_g1.json#atT.E_r --> |
| | $\lvert E_v\rvert$ | 7.05e-12 <!-- src: logs/gate/inplane/scores/slab_e0p15_g1.json#atT.E_v!abs --> | 1.95e-11 <!-- src: logs/gate/envelope/scores/v110/slab_e0p15_g1.json#atT.E_v!abs --> |
| | worst violation | 0 <!-- src: logs/gate/inplane/scores/slab_e0p15_g1.json#worst --> | 0 <!-- src: logs/gate/envelope/scores/v110/slab_e0p15_g1.json#worst --> |
| `slab_e0p15_g0p25` | $E_r$ | 9.41e-6 <!-- src: logs/gate/inplane/scores/slab_e0p15_g0p25.json#atT.E_r --> | 9.41e-6 <!-- src: logs/gate/envelope/scores/v110/slab_e0p15_g0p25.json#atT.E_r --> |
| | $\lvert E_v\rvert$ | 7.06e-12 <!-- src: logs/gate/inplane/scores/slab_e0p15_g0p25.json#atT.E_v!abs --> | 1.01e-11 <!-- src: logs/gate/envelope/scores/v110/slab_e0p15_g0p25.json#atT.E_v!abs --> |
| | worst violation | 0 <!-- src: logs/gate/inplane/scores/slab_e0p15_g0p25.json#worst --> | 0 <!-- src: logs/gate/envelope/scores/v110/slab_e0p15_g0p25.json#worst --> |

- **$\varepsilon/H=0.15$ is bounded to round-off** at $\gamma=1$ and 0.25. At 0.10, $\phi$ leaves $[0,1]$ by
  $1.2\times10^{-10}$ <!-- src: logs/gate/envelope/scores/v110/slab_e0p10_g1.json#worst --> on v1.1.0 and
  $4.2\times10^{-13}$ <!-- src: logs/gate/inplane/scores/slab_e0p10_g1.json#worst --> on develop.
- **$E_s$ is not reported.** Both interfaces ($x=0.3$, 0.7) sit on element-boundary nodes, so $E_s$ counts
  round-off sign flips there: 0 <!-- src: logs/gate/envelope/scores/v110/slab_e0p10_g1.json#atT.E_s --> at
  $\varepsilon/H=0.10$, 0.0227 <!-- src: logs/gate/envelope/scores/v110/slab_e0p15_g1.json#atT.E_s --> at 0.15.
- **The $t=0$ map leaves $E_r$ unchanged here.** The old branch, which started from the exact distance, gave
  $E_r$ 6.0035e-5 <!-- src: logs/gate/refs/slab_e0p10_g1.json#E_r --> at $\varepsilon/H=0.10$ in its last frame
  ($t=T+\Delta t$); this code gives 6.0035e-5 <!-- src: logs/gate/envelope/scores/v110/slab_e0p10_g1.json#last.E_r -->
  at the same frame.
- **The $\phi$ normal fails here.** On the old branch, $\phi$'s own normal gave $E_r\approx1.2$ at
  $\varepsilon/H=0.10$, against $6\times10^{-5}$ with $\psi$'s (`git show e5275e4898d:examples/advecting_slab_1d/README.md`,
  §3.1; mostly before the gradient floor, so for direction only).

## 4. Limitations

- **No strain**, and the normal carries only a sign: what this case picks out has to be checked on Rider–Kothe.
- **Mass at $\varepsilon/H=0.10$ took the out-of-plane normal.** With $n_y$ and $n_z$ in the compression,
  $\lvert E_v\rvert$ was $2.26\times10^{-9}$<!-- src: logs/gate/stageB/scores/dev/slab_e0p10_g1.json#atT.E_v!abs -->, above 10× $\phi$'s tolerance (V3, `../METHOD.md` §8); without them it is
  $6.8\times10^{-12}$<!-- src: logs/gate/inplane/scores/slab_e0p10_g1.json#atT.E_v!abs -->. Why those round-off-sized components cost mass is not diagnosed.
- **Re-distancing from the reseed fails here at $N=10$**, which is why $\psi$ at $t=0$ comes from the inverse map
  in every case (`../NEXT_SESSION.md`).

## 5. Running

```bash
source ../env/setup-env.sh     # CPU only: N = 10 is above the CUDA CFL kernel's cap of 9
./run.sh                       # the three cases, one after another, one rank each
./run.sh slab_e0p10_g1         # one case
```

On develop each case takes about 9 min <!-- src: =t/60; t=logs/gate/rerun_d25.log#line:slab_e0p10_g1 dev rc=0 !pick=1 -->
on one CPU rank.

## Evidence

`visualize.ipynb` scores the shipped cases from their outputs and draws `evidence/slab_profiles.png` (profiles at $T$).
