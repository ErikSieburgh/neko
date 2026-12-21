# The method

Neko's Conservative Diffuse Interface (CDI) equation for a phase field $\phi$, with the compression term's
interface normal taken from a separately transported signed distance $\psi$. The code is one module,
[`common/psi_cdi.f90`](common/psi_cdi.f90); the five cases are thin user files around it.

**What comes from where.**
- **The $\psi$ machinery** (SVV transport; re-initialization by a reseed from $\phi$ and the re-distancing
  equation) takes its equation forms and parameters from Saini & Tomboulides (JCP 2026). Equation numbers below
  are theirs.
- **The transported-distance normal is not theirs.** By their own account it is adopted from Al-Salami, Kamra &
  Hu (JCP 2021) [their 29]. Their Eq. (44) is the classical level-set re-distancing equation of Sussman, Smereka &
  Osher (JCP 1994) [their 15].
- **The $\phi$ equation is Neko's CDI**, not their split conservative level set (CLS, Eqs. 38–39). That is the
  one intended difference.
- **Why CDI needs a $\psi$ normal at all** on a spectral element method is the sibling repo's investigation
  (`../neko-multiphase/CDI_IN_SEM.md`). It is not re-derived here.

The code carries no equation numbers or paper symbols: keys and routines describe the operation (`redistancing`, `seed_from_phi`). This file
maps them to the paper.

## 1. Notation

- $\phi$: the phase field, 0 to 1 (Neko scalar `s`). $\psi$: the signed distance, positive inside (scalar `psi`).
- **Saini's names are transposed**: his $\psi$ is our $\phi$, his $\phi$ our $\psi$.
- $H$: the element edge. $N$: the polynomial order. $\varepsilon$: the interface width.
- **Width is quoted as $\varepsilon/H$.** Saini's Eq. (36) writes $\varepsilon=\xi H$ with $\xi=c/N$, so his
  $\xi$ is our $\varepsilon/H$.
- $u_{\max}$: the flow's peak speed. $\Gamma=\gamma u_{\max}$. $|\mathbf u|$: the local speed.

## 2. The $\phi$ equation

$$\frac{\partial\phi}{\partial t}+\mathbf u\cdot\nabla\phi
=\nabla\cdot(\varepsilon\Gamma\nabla\phi)+\Gamma\,\nabla\cdot\big(-\phi(1-\phi)\,\mathbf n\big),
\qquad \mathbf n=\frac{\nabla\psi}{\max(|\nabla\psi|,\,10^{-6})},\ \text{in-plane components only}$$

- **Compression** is a user source term (`compression_rhs`), explicit.
- **Diffusion** $\varepsilon\Gamma$ is the scalar's conductivity (`cdi_material_properties`), implicit. It is
  physical: it balances the compression to hold a tanh of width $\varepsilon$. SVV never replaces it.
- **Rider–Kothe's $\Gamma$ follows the flow:** $\Gamma=\gamma u_{\max}|\cos(\pi t/T)|$. The compression reads it
  at $t_n$, the diffusion at $t_{n+1}$ (Neko calls the property hook after advancing `time%t`).
- **The normal** (`unit_normal`): the element gradients are averaged at shared nodes (gather–scatter, then the
  multiplicity), then normalised. The floor $10^{-6}$ <!-- src: common/psi_cdi.f90#line:GRAD_FLOOR = --> is load-bearing: a flat $\psi$ has a round-off gradient
  ($1.8\times10^{-14}$ in U3<!-- src: common/psi_cdi.f90#line:round-off gradient of a flat field -->), and dividing by it gives a unit vector in a random direction, whose divergence is an
  exponential source on $\phi$. Do not lower it.
- **The compression's normal is in-plane.** Every case is one element thick in $z$ (the slab also in $y$), and each
  user file declares its in-plane directions (`ndir`, 2; the slab 1). `compression_rhs` keeps only those components of
  $\mathbf n$, cut after the 3D normalisation (U9). With $n_z$ kept, Rider–Kothe left $[0,1]$ on the middle
  $z$-layer late in the run at $H=1/32$ and diverged at $N=6$. The mechanism has three steps:
  1. $\phi$'s loose solve leaves a $z$-dependent error, and the under-resolved tail amplifies it into layer-to-layer
     differences.
  2. Each reseed copies them into $\psi$. Nothing damps $\psi$ in $z$: its SVV is in-plane and its diffusion is $10^{-16}$.
  3. $n_z$ then turns them into over- and undershoots of $\phi$ (`rider_kothe/README.md` §3).

  The re-distancing keeps the 3D normal: zeroing $n_z$ in the compression alone was enough.
- **No SVV on $\phi$.** SVV is a $\psi$-only knob. In the sibling repo, SVV on $\phi$ only delayed the $\phi$
  normal's growth, which lives in Legendre modes 0–2, where SVV cannot act.
- **No re-initialization phase for $\phi$:** the compression lives inside $\phi$'s transport. The $\psi$ normal adds
  one transported scalar and, where $\psi$ is maintained, the periodic re-distancing.

**Stepping** is Neko's scalar scheme: BDF$k$ for the implicit diffusion, EXT$k$ for advection and compression,
$k$ = `numerics.time_order`.
- Slab, Zalesak and drop: $k=3$<!-- src: zalesak_disk/zalesak_e0p2449_g0p125.case#case.numerics.time_order -->.
- Rider–Kothe: $k=2$<!-- src: rider_kothe/rk_h64_g0p5.case#case.numerics.time_order -->, BDF2 with Neko's modified EXT3, as Saini's code runs BDF2.
- Transport is dealiased in every case (`numerics.dealias`).

**The step size** is set by CDI's explicit compression, not by the advective CFL:
- $C_{\text{comp}}=\gamma u_{\max}\Delta t/h_{\text{GLL,min}}\le 0.05$
  <!-- src: common/psi_cdi.f90#line:C_COMP_MAX = --> stops the run otherwise (`report_resolution`). The 0.05 is a
  safe value, not a measured stability boundary.
- `variable_timestep` is refused: Neko would size $\Delta t$ from the advective CFL alone.

## 3. $\psi$: transport, SVV, and the start

**Transport** is Saini's Eq. (43): advection, with SVV the only dissipation ($\psi$'s conductivity is $10^{-16}$<!-- src: common/psi_cdi.f90#line:LAMBDA_NONE = -->):

$$\frac{\partial\psi}{\partial t}+\mathbf u\cdot\nabla\psi=-\frac{|\mathbf u|}{u_{\max}}\,
\mathbf B^{-1}\mathbf S_{vv}\psi,\qquad \nu=c_0\,u_{\max}\frac{H}{N}.$$

- **The operator** (`psi_svv_t`): $\mathbf S_{vv}=\tilde D^T\nu G\tilde D$, $\tilde D=\hat B\hat Q\hat B^{-1}D$,
  $\hat Q=\operatorname{diag}((k/N)^{N_{svv}})$, $N_{svv}=N/$`nsvv_ratio` (Eqs. 22–28). It sees only the top
  modes of each element and annihilates constants.
- **The local speed** (Eqs. 29, 31, 33): the pointwise $|\mathbf u(\mathbf x,t_n)|/u_{\max}$ multiplies the
  assembled operator from the left. That equals Eq. (33)'s element-local $\mathbf D_\mu$ because $|\mathbf u|$ is
  continuous.
- **Explicit**, through the source term. Saini's is implicit in the Helmholtz operator (p. 7–8). The build stops if
  $\Delta t\,\rho(\mathbf B^{-1}\mathbf S_{vv})>0.4$<!-- src: common/psi_cdi.f90#line:dt*this%rho .gt. -->: BDF3/EXT3 carries a real negative eigenvalue only up to 0.952<!-- src: common/psi_cdi.f90#line:eigenvalue up to -->.
- **Shipped:** $N/2$<!-- src: zalesak_disk/zalesak_e0p2449_g0p125.case#case.cdi.svv_psi.nsvv_ratio -->, $c_0=0.1$ <!-- src: zalesak_disk/zalesak_e0p2449_g0p125.case#case.cdi.svv_psi.c0 --> in every coupled case: Saini's value for his distance transport (§4.5, p. 21).
- **Always on.** Both keys are required and must be $>0$; a $\psi$ scalar without a user source term stops after
  step 1. On the old branch (Zalesak, ten turns), $E_r$ without it was 9.2×, 46.8× and 256×
  <!-- src: e5275e4898d:examples/zalesak_disk/README.md#line:Without SVV on $\psi$ (appendix rows) --> worse at
  $N=3$, 5, 7, and $p$-refinement reversed.

**The normal needs a direction, not a distance.** For any increasing $f$, $\nabla f(\psi)/|\nabla f(\psi)|=\mathbf n$.
What is required: the zero set on the interface, and $\nabla\psi\ne0$ near it. Transport keeps the zero set
material, and only normal strain changes $|\nabla\psi|$:
$D|\nabla\psi|/Dt=-|\nabla\psi|\,(\mathbf n\cdot\nabla\mathbf u\cdot\mathbf n)$. So rigid rotation and uniform
advection (slab, Zalesak, drop) cannot test whether $\psi$ needs maintaining; Rider–Kothe can.

**$\psi$ at $t=0$** (`psi_at_t0`, every coupled case): the inverse of the tanh profile,

$$\psi=\varepsilon\ln\frac{\phi+\delta}{1-\phi+\delta},$$

with $\delta=e^{-k}$, $k=25$<!-- src: common/psi_cdi.f90#line:PHI_DELTA = real(exp( !neg -->.

- It reads $\phi$ alone; no analytic distance is evaluated.
- **It is a softplus, not a clip.** $\phi=\tfrac12(1+\tanh(d/2\varepsilon))$ is the logistic of $d/\varepsilon$, so
  away from the interface the map is $\psi\approx\pm\varepsilon\ln(e^{|d|/\varepsilon}+\delta)$. It returns $d$ near the
  interface, with an error of about $\varepsilon e^{|d|/\varepsilon-25}$, and bends over about $\varepsilon$ to a smooth
  plateau at $\pm25\varepsilon$. U8 checks the bound $\varepsilon\delta(1+e^5)$, plus $10^{-12}$ for round-off, on $|d|<5\varepsilon$ (§8).
- **Why $\delta$ is this large.** $\delta\approx1.4\times10^{-11}$ <!-- src: =exp(-k); k=common/psi_cdi.f90#line:PHI_DELTA = real(exp( !neg -->
  is about $10^5$ times $\phi$'s round-off near 0 and 1 in double precision, so round-off in $\phi$ does not show
  in $\psi$. With a vanishing offset ($10^{-100}$), $\psi$ jumped from about $37\varepsilon$ <!-- src: logs/docs/psi0_saturation.txt#line:drop: !pick=1 --> to $230\varepsilon$
  <!-- src: logs/docs/psi0_saturation.txt#line:drop: !last --> within one GLL spacing, where $\phi$ rounds to 0 or 1.
  Transporting that cliff spoiled the band normals before the first output, and the drop's $E_r$ was 5
  <!-- src: logs/t0_investigation/STAGE4.md#line:| 0.125 | ×5.14 --> to 21 <!-- src: logs/t0_investigation/STAGE4.md#line:| 0.5 | ×21.2 --> times the exact-distance start's (`logs/t0_investigation/STAGE4.md`). With $e^{-25}$ the drop reproduces that start
  (`advecting_drop/README.md`).
- **Not in single precision:** there $\phi$'s round-off (about $6\times10^{-8}$) exceeds $\delta$, and $\psi$ steps
  at the knee again (`NEXT_SESSION.md`).
- **It is not Saini's start.** His Algorithm 1, line 2, builds $\psi$ by re-distancing from the reseed. He names
  the direct inverse mapping (Shukla [26], Waclawczyk [27]) and calls it "quite susceptible to spurious
  oscillations" (p. 9). We use it once, on the analytic tanh initial condition, where it is exact.
- **Why not the build:** re-distancing from the reseed failed on the slab at $N=10$
  <!-- src: advecting_slab_1d/slab_e0p10_g1.case#case.numerics.polynomial_order --> (`NEXT_SESSION.md`).
- `redistance_circles` has no phase field: its $\psi_0$ is the problem's skewed initial condition.

## 4. Re-initialization (Rider–Kothe only)

Saini's operation (Algorithm 1, lines 19–20), with `reinitialize = true`. Every `reinit.interval`, after the
scalar step:
1. **Reseed** (`seed_from_phi`, Eq. 47): $\psi\leftarrow r\,(\phi-\tfrac12)$, $r$ = `redistancing.seed_scale`.
2. **Re-distance** (`redistance`, Eq. 44) for $\lceil$`extent_h`$\cdot H/\Delta\tau\rceil$ pseudo-steps, with
   $\phi$ fixed and the sign guard against $\operatorname{sgn}(\phi-\tfrac12)$ (§5).
3. **Restart the history:** `nadv = ndiff = 0`, so the next step is BDF1/EXT1. The event replaces $\psi$ after
   Neko has updated its lags; without a restart BDF3 would settle at
   $\psi_{old}+\tfrac{11}{6}(\psi_{new}-\psi_{old})$. The lag counters are shared, so this restarts $\phi$'s
   history too.

The first event is one interval in: $\psi$ at $t=0$ comes from the map (§3), not from an event.

**A reseed takes $\phi$'s interface as the truth.** It is safe only while $\phi$'s interface is better than the
transported $\psi$'s. On the old branch, under strain ($t=2$–4) the rebuilt normal was 4.3–8.6°
<!-- src: e5275e4898d:REDISTANCING.md#line:is 4.3–8.6° off --> off the exact interface while $\phi$'s own was
0.6–4.1°, and $\psi$ after an event is not a distance in the band: band-mean $|\nabla\psi|$ 1.64–1.66
<!-- src: e5275e4898d:examples/rider_kothe/README.md#line:1.64–1.66 --> at $H=1/64$ ($25H$ leaves the steep seed only
partly relaxed; it reaches 1.09 <!-- src: e5275e4898d:REDISTANCING.md#line:1.09 by --> by $75H$).

**The terms.** Saini's "re-distancing equation" is Eq. (44) itself; his "re-initialization" is the reseed then
Eq. (44). There is no in-place relaxation mode.

## 5. The re-distancing equation

$$\frac{\partial\psi}{\partial\tau}+\mathbf w\cdot\nabla\psi=\operatorname{sgn}(\psi)+S_{vv}(\psi),\qquad
\mathbf w=\operatorname{sgn}(\psi)\,\mathbf n,\qquad \operatorname{sgn}(\psi)=\tanh\frac{\psi}{2w_s}$$

One pseudo-step $n\to n+1$ of `redistance` (Eqs. 34–35, 44–46):

$$F^m=\operatorname{sgn}(\psi^m)-\mathbf B^{-1}\mathbf C(\mathbf w^m)\psi^m,\qquad
\hat\psi=\tfrac1{b_0}\Big(\textstyle\sum_j\beta_j\psi^{n+1-j}+\Delta\tau\sum_ja_jF^{n+1-j}\Big),\qquad
\big(\mathbf B+\tfrac{\Delta\tau}{b_0}\mathbf D_\mu\mathbf S_{vv}\big)\psi^{n+1}=\mathbf B\hat\psi,$$

then the guard.
- **Scheme** (`redist_bdf_step`): BDF1/EXT1 on step 1, then BDF2/EXT2, $b_0=3/2$, $\beta=(2,-\tfrac12)$,
  $a=(2,-1)$.
- **$\mathbf w$ is a function of $\psi$, not a velocity.** It is re-formed from each level's own $\psi$; the
  history holds $F^m$, never $\mathbf w$. A frozen, lagged or extrapolated $\mathbf w$ leaves growth at up to
  $1/(2w_s)$ on the zero set (`git show e5275e4898d:REDISTANCING.md`, §4). So Eq. (44) never goes through Neko's
  scalar solver, whose velocity is an external field.
- **$\mathbf C(\mathbf w)\psi$ is dealiased** on $\lfloor3(N+1)/2\rfloor$ points per direction (Neko's
  `adv_dealias_t`), as Saini's code does (not printed).
- **The SVV is the printed Eq. (31) form** (`svv_step_weighted`): $\mathbf D_\mu=|\operatorname{sgn}\psi^n|$
  multiplies the assembled $\mathbf S_{vv}$ from the left, with $\nu=c_0\cdot1\cdot H/N$. The paper takes Eq. (44)'s maximum
  characteristic speed as unity (p. 12) for $\Delta\tau$; the pointwise $\lvert\mathbf c\rvert=\lvert\operatorname{sgn}\psi\rvert$
  and its time level $\psi^n$ are not printed. $\mathbf D_\mu$ vanishes on the zero set, so the SVV cannot move the interface. With
  $\psi^{n+1}=\hat\psi+\mathbf D_\mu z$ the system is symmetric; CG solves it to $10^{-12}$
  <!-- src: common/psi_cdi.f90#line:RTOL = --> relative; the run stops if CG misses that in 200
  <!-- src: common/psi_cdi.f90#line:MAXIT = --> iterations or the residual is NaN.
- **The sign guard** (Saini's code, `constrainTLSR`; not printed): a node whose $\psi^n$ disagrees in sign with
  the reference keeps $\psi^n$. The reference is $\operatorname{sgn}(\phi-\tfrac12)$ in an event and
  $\operatorname{sgn}\psi_0$ in `redistance_circles`.
- **The sign width** $w_s$ = `redistancing.sign_width` = 0.25<!-- src: rider_kothe/rk_h64_g0p5.case#case.cdi.redistancing.sign_width -->, not the phase-field $\varepsilon$ that Eq. (46) prints.
  It is Saini's code (`signls`), "intentional and recommended" (his email): an $H$-free sign function is meant to give a
  mesh-independent re-distancing distance. His code divides $\psi$ by the smallest domain extent $L$ first; on the
  coupled cases' unit boxes $L=1$ in-plane, and his circles case sets $L=1$. Against $w_s=H/N$ it slows every
  near-interface rate by $0.25/(H/N)$, 3.75–40× <!-- src: e5275e4898d:examples/redistance_circles/README.md#line:3.75 --> over the circles cells. The reseed's $\operatorname{sgn}\psi$ is about
  $0.2(\phi-\tfrac12)\le0.1$ near the interface, so characteristics move at about 0.1: that is why the extent is $25H$,
  not $2.5H$.
- **Walls:** from a flat seed, the reseed front can capture a natural-BC wall at $N\ge7$ (old branch, 1D replica).
  The coupled cases are periodic; a walled case needs that check.
- **Odd in $\psi$:** Eq. (44) and the scheme are odd in $\psi$, so an initial condition's sign convention cannot
  matter.
- **No convergence test:** a fixed step count, as in his code.

## 6. Keys

Every method value is a required `case.cdi` key; there are no defaults (`psi_cdi_read`). A value must be $>0$.

| key | read by | shipped | Saini |
|---|---|---|---|
| `epsilon`, `gamma` | coupled | per case | Eq. (36); his $\phi$ has no $\gamma$ |
| `svv_psi.nsvv_ratio`, `.c0` | coupled | 2, 0.1 | §4.5 (p. 21) |
| `reinitialize` | coupled | false; true on Rider–Kothe | Algorithm 1 |
| `reinit.interval` | `reinitialize` | 0.5 | $\Delta t_{tls}$, §4.5 |
| `redistancing.seed_scale` | `reinitialize` | 0.1 | $r_f$, Eq. (47) (p. 9) |
| `redistancing.sign_width` | `reinitialize`; circles | 0.25 | his code |
| `redistancing.dtau` | `reinitialize`; circles | $H/(N{+}1)$; circles $5\times10^{-4}$ | §3.4 (p. 12); §4.4 (p. 19) |
| `redistancing.extent_h` | `reinitialize` | 25 | his code; $2.5$ printed (p. 21) |
| `redistancing.tau_end` | circles | 6 | §4.4 (p. 19) |
| `redistancing.svv.nsvv_ratio`, `.c0` | `reinitialize`; circles | 4, 2; circles 6, 2 | §4.5 (p. 21); §4.4 (p. 19) |

- `reinit` and `redistancing` stop a coupled run whose `reinitialize` is false.
- **Gone keys stop the run:** `normal`, `psi_init`, `redistance`, `svv_phi`, `svv_psi_local`, `grad_floor`,
  `svv_psi.implicit`, `report_every`, `band_report_every`, `ic`.
- **Fixed in the code:** geometry, velocity and exact solutions (in the case files); the floor and the
  compression and SVV limits above; at most 50000 <!-- src: common/psi_cdi.f90#line:REDIST_NSTEPS_MAX = -->
  pseudo-steps per event; the log every 100 <!-- src: common/psi_cdi.f90#line:LOG_EVERY = --> steps.

## 7. Saini's configuration and ours

Sources: the paper (page), his email of 2026-09, and his code (`nandu90/nekLS_Examples@jcp`,
`nandu90/Nek5000@nekLS`) as the old branch read it (`git show e5275e4898d:CDI_METHOD.md`, §6; not re-read here).
Case values (meshes, $\Delta t$) are in each case README.

| setting | Saini | ours |
|---|---|---|
| phase-field equation | CLS: Eq. (38) with SVV, plus the Eq. (39) re-sharpening every $\Delta t_{cls}$, with diffusion projected onto $\mathbf n$; his code freezes $\mathbf n$ over each re-sharpening | Neko's CDI, $\mathbf n$ read at every node every step, isotropic diffusion, no SVV. **The intended difference** |
| physical time scheme | BDF2 with Nek's EXT3 coefficients (his public cases); BDF3/EXT3 printed for §4.5 at $H=1/128$ | Rider–Kothe `time_order` 2; the others 3 |
| $\Delta t$ | advective CFL | the compression limit (§2) |
| `svv_psi` | $N/2$, $c_0=0.1$, local $\lvert\mathbf u\rvert$, implicit | the same, explicit |
| $\nu$'s length | $\mathbb H=2J_e^{1/d}$, local | the element edge, one value; equal on these uniform one-element-thick meshes |
| compression normal | 2D (his meshes are 2D) | in-plane components of the 3D unit normal (`ndir`); the re-distancing's $\mathbf w$ stays 3D (§2) |
| SVV directions | all, full $G$ | in-plane only (`ndir` 2; 1 on the slab); off-diagonal $G$ dropped. The fields are $z$-invariant; the build stops if $G_{12},G_{13},G_{23}\ne0$ |
| mass matrix | "consistent" (p. 8) | the diagonal GLL mass $\mathbf B$, as Neko |
| $\psi$ at $t=0$ | re-distancing from the reseed (Algorithm 1, line 2; "including at the initial step", p. 21) | the inverse tanh map (§3) |
| re-initialization | every $\Delta t_{tls}$ (0.5 in §4.5): Eq. (47), then Eq. (44) | the same, from $t=0.5$; Rider–Kothe only |
| sign width, Eq. (46) | 0.25 on $\psi/L$ (his code); $\varepsilon$ printed | 0.25 |
| extent | $25H$ (his code); $2.5H$ printed (p. 21) | $25H$ |
| $\Delta\tau$ | $H/(N{+}1)$ (§3.4), capped at a Nek CFL of 1 | $H/(N{+}1)$ at full precision, no cap |
| pseudo-time scheme | BDF2/EXT2 printed; his code extrapolates with EXT3 | BDF2/EXT2, BDF1 first |
| Eq. (44) SVV | Eq. (31), left-multiplied; $N/4$, $c_0=2$ (§4.5) | the same; $\mathbf D_\mu$ omits $\lvert\mathbf n\rvert$, which differs only where $\lvert\nabla\psi\rvert$ is below the floor |
| $\mathbf C(\mathbf w)\psi$ | dealiased (his code, email) | dealiased |
| sign guard | against $\phi-\tfrac12$ (his code, email) | the same |
| history after an event | restarted (`ireset_ls`) | restarted |
| $E_r$, $E_s$, $E_v$ | his code divides by the area *outside* the disk | Eqs. (79)–(81) as printed (§9) |

## 8. Verification

What each check shows, at which commit. Records are in `logs/gate/` (gitignored, local); `STATUS.md` there is
the index.

**Unit tests** (`tests/psi_cdi_tests.f90`, `tests/run_tests.sh unit`; all PASS at `8661457484f` on v1.1.0 and at
`747749f3226` on develop, with the same values to the digits shown except U8 and the U1 symmetry defect, $1.1\times10^{-17}$
<!-- src: logs/gate/tests_747749f3226.txt#line:S_vv symmetry defect --> on develop; all PASS again at `1f2cb0bd137`, which added U9):

<!-- results: labels=2 -->
| test | what is exact | measured |
|---|---|---|
| U1 | $\mathbf S_{vv}$ symmetric | 2.1e-17 <!-- src: logs/gate/tests_8661457484f.txt#line:S_vv symmetry defect --> |
| U1 | constants in its nullspace | 1.6e-13 <!-- src: logs/gate/tests_8661457484f.txt#line:S_vv p --> |
| U1 | filter eigenvalues $(k/N)^{N_{svv}}$ | 1.1e-16 <!-- src: logs/gate/tests_8661457484f.txt#line:filter eigenvalue --> |
| U2 | $\mathbf D_\mu=0$ nodes unchanged | 0 <!-- src: logs/gate/tests_8661457484f.txt#line:D_mu = 0 nodes unchanged --> |
| U2 | weighted SVV step, CG residual | 9.4e-13 <!-- src: logs/gate/tests_8661457484f.txt#line:weighted SVV step residual --> |
| U3 | zero field gives $\mathbf n=0$ | 0 <!-- src: logs/gate/tests_8661457484f.txt#line:zero field: n = 0 --> |
| U3 | constant field: $\lvert\mathbf n\rvert$ under the floor | 1.8e-8 <!-- src: logs/gate/tests_8661457484f.txt#line:constant field --> |
| U3 | linear field: $\mathbf n$ exact | 1.7e-14 <!-- src: logs/gate/tests_8661457484f.txt#line:linear field --> |
| U9 | compression, $\psi=z$: no out-of-plane part (main's module fails by 1.6) | 3.1e-15 <!-- src: logs/gate/inplane/tests_1f2cb0bd137.txt#line:psi = z: no out-of-plane part --> |
| U9 | compression, tilted $\psi$: in-plane part kept, scaled by $1/\lvert\nabla\psi\rvert$ | 2.9e-14 <!-- src: logs/gate/inplane/tests_1f2cb0bd137.txt#line:tilted psi: in-plane part kept --> |
| U9 | compression, `ndir` 1, $\psi=y$: no $n_y$ (a cut of $n_z$ only fails by 0.21) | 1.2e-14 <!-- src: logs/gate/inplane/tests_1f2cb0bd137.txt#line:ndir = 1, psi = y --> |
| U4 | `smoothed_sign` $=\tanh(\psi/2w_s)$ | 0 <!-- src: logs/gate/tests_8661457484f.txt#line:U4 smoothed_sign --> |
| U5 | BDF2/EXT2 exact on $d\psi/d\tau=c$ | 7.8e-16 <!-- src: logs/gate/tests_8661457484f.txt#line:BDF2/EXT2 exact --> |
| U5 | BDF2/EXT2 exact on $d\psi/d\tau=c+k\tau$ from exact history (an EXT1 mutant fails by 3.3e-3) | 2.2e-16 <!-- src: logs/gate/coverage_dev/run_tests_unit/run.log#line:d psi/d tau = c + k tau -->† |
| U6 | reseed $=r(\phi-\tfrac12)$ | 0 <!-- src: logs/gate/tests_8661457484f.txt#line:reseed from phi --> |
| U6 | history counters zero after an event | 0 <!-- src: logs/gate/tests_8661457484f.txt#line:history counters --> |
| U7 | empty band: no nodes | 0 <!-- src: logs/gate/tests_8661457484f.txt#line:empty band --> |
| U8 | inverse tanh map returns the distance, within $\varepsilon\delta(1+e^5)+10^{-12}=1.05\times10^{-10}$ on $\lvert d\rvert<5\varepsilon$ | 6.9e-11 <!-- src: logs/gate/tests_747749f3226.txt#line:inverse tanh map --> |

- † From the unit run of the coverage build at `1b38d29a0a9`, which added the check.
- **Guards:** eleven death tests, one per input or safety guard, each stops the run with its own message
  (`run_tests.sh guards`).
- **Tolerances changed from the plan:** U1 symmetry is normalised by $\lVert q\rVert\lVert Sp\rVert$; U3's linear
  bound is $10^{-13}$ (the derivative's round-off) and the constant-field bound $10^{-6}$.

**Verification cases** (answers exact, independent of the old code). V4, V2 and V1 at $N\le12$ on develop at
`747749f3226`; V1 at $N=14$, 16 on v1.1.0 at `8661457484f`, before $\delta=e^{-25}$; its $N\le12$ values equal
develop's to the digits shown, which bridges the two:

<!-- results: labels=2 -->
| id | test | $N=8$ | $N=10$ | $N=12$ | $N=14$ | $N=16$ | verdict |
|---|---|---|---|---|---|---|---|
| V4 | re-distancing a straight line, drift (N = 4, 6, 8) | 2.5e-5 <!-- src: logs/gate/tests_747749f3226.txt#line:LINE N=4 --> | 2.6e-7 <!-- src: logs/gate/tests_747749f3226.txt#line:LINE N=6 --> | 2.3e-9 <!-- src: logs/gate/tests_747749f3226.txt#line:LINE N=8 --> | – | – | PASS |
| V1 | slab at rest, $\max\lvert\phi-\phi_e\rvert$ | 4.473e-4 <!-- src: logs/gate/v1_ext_8661457484f.txt#line:N=8 --> | 9.558e-5 <!-- src: logs/gate/v1_ext_8661457484f.txt#line:N=10 --> | 1.513e-5 <!-- src: logs/gate/v1_ext_8661457484f.txt#line:N=12 --> | 3.744e-6 <!-- src: logs/gate/v1_ext_8661457484f.txt#line:N=14 --> | 4.816e-7 <!-- src: logs/gate/v1_ext_8661457484f.txt#line:N=16 --> | **FAIL** |
| V2 | slab translating, $E_r$ | 3.547e-4 <!-- src: logs/gate/v1v2_747749f3226.txt#line:v2 N=8 --> | 5.988e-5 <!-- src: logs/gate/v1v2_747749f3226.txt#line:v2 N=10 --> | 9.474e-6 <!-- src: logs/gate/v1v2_747749f3226.txt#line:v2 N=12 --> | – | – | PASS |

- **V4** (`tests/line_n*.case`): without dealiasing a straight line is a discrete steady state; with it, the drift
  must vanish under refinement. It falls about 100× per step of 2 in $N$. (V4's columns are $N=4,6,8$.)
- **V1** (`tests/slab_v1_*.case`, $u=0$, $\varepsilon=0.01$<!-- src: tests/slab_v1_n8.case#case.cdi.epsilon -->, to $t=1$): the 1D tanh is the CDI equilibrium. The
  preregistered bar is a fall of at least 10× per step of 2 in $N$. The steps are 4.68, 6.32, 4.04 and 7.77<!-- src: logs/gate/v1_ext_8661457484f.txt#line:ratios per step -->: exponential
  convergence, about 929× <!-- src: =a/b; a=logs/gate/v1_ext_8661457484f.txt#line:N=8 !last; b=logs/gate/v1_ext_8661457484f.txt#line:N=16 !last --> over $N=8$–16, but slower than the bar. The reference is not the limit: its nearest-interface
  error is about $e^{-0.2/\varepsilon}=2\times10^{-9}$<!-- src: =exp(-0.2/e); e=tests/slab_v1_n8.case#case.cdi.epsilon -->. **It stays a FAIL.**
- **V2** (`tests/slab_v2_*.case`, $u=1$, one period): the exact solution is the translated tanh; $E_r$ falls with
  $N$.
- **V3** (mass, `logs/gate/V3.md` by `v3.py`, on `747749f3226`): $\lvert E_v\rvert$ at $T$ within 10× $\phi$'s solver
  tolerance. 18 of 19 runs passed. **`slab_e0p10_g1` failed** with $\lvert E_v\rvert=2.26\times10^{-9}$ <!-- src: logs/gate/stageB/scores/dev/slab_e0p10_g1.json#atT.E_v!abs --> against 10× its
  tolerance $10^{-10}$<!-- src: advecting_slab_1d/slab_e0p10_g1.case#case.scalars.0.solver.absolute_tolerance -->. With the in-plane normal (no $n_y$, $n_z$ on the slab) it is $6.8\times10^{-12}$<!-- src: logs/gate/inplane/scores/slab_e0p10_g1.json#atT.E_v!abs -->, a pass;
  why those round-off-sized components cost mass is not diagnosed. V3 has not been rerun as a whole on
  `1f2cb0bd137`. $\lvert E_v\rvert$ is also in every case README.

**Regression against the old branch** (`eriksie/psi-transport/clean-setup`):
- **Stage A, bit for bit on v1.1.0:** every shipped `.case` against the old user file run with the same values
  (the same $\Delta\tau$ literal on Rider–Kothe), the old copy patched only for the intended changes: local
  $\lvert\mathbf u\rvert$, the filled `s_lambda_tot`, the shared compression, the $t=0$ map, and on the RK runs that
  reach an event, $\lvert\mathbf c\rvert=1$ in the re-distancing SVV, as the reference ran it. **0 ULP in every
  field and frame compared**, all 20 cases: circles ×4 in full (`stageA/RESULT_circles_.md`, also equal to the
  reference frame); `rk_h32_g0p5` in full, 101 frames and 16 events (`stageA/RESULT_rk__686f6753cec.md`); the slab
  ×3, Zalesak ×2, drop ×2 (`stageA/RESULT_slab__zalesak__drop_.md`) and the other eight RK cases for 300 steps.
  After $\delta=e^{-25}$, again for the slab, Zalesak, the drop and RK ×9 against the old file with that map: 0 ULP
  (`stageA_d25/RESULT_slab__zalesak__drop__rk_.md`, v1.1.0 twin `2fa718cdba8`). The circles do not call the map.
- **The round-off envelope** (`envelope/BANDS.md`): each gated case against a twin whose $\Delta t$ (circles:
  $\Delta\tau$) is $\times(1+10^{-14})$. The band is 3× the relative difference, floored at $10^{-12}$; where the base
  metric is below $10^{-10}$ (most $E_v$, `slab_e0p10_g1`'s $E_s=0$) it is 3× the absolute difference. RK `h64_g1`,
  `_g0p1`, `_g0p25` have no twin and use `rk_h64_g0p5`'s band (preregistered); the $H=1/128$ rows have none.
  `rk_h64_g0p1` failed that borrowed band and got its own twin: its $E_r$ band is $4.0\times10^{-4}$<!-- src: logs/gate/envelope/BANDS.md#line:| rk_h64_g0p1 | !pick=0 -->, against
  $1.1\times10^{-7}$ <!-- src: logs/gate/envelope/BANDS.md#line:| rk_h64_g0p5 | !pick=0 --> at $\gamma=0.5$. A weak pull is far more sensitive to round-off.
- **Stage B, develop against v1.1.0:** develop at `747749f3226` against v1.1.0 at `2fa718cdba8`, every case except
  $H=1/128$, at the frame nearest $T$: 40 <!-- src: logs/gate/REPORT.md#line:| stage B: develop !pick=-2 --> of 40 <!-- src: logs/gate/REPORT.md#line:| stage B: develop !pick=-1 --> metrics inside their band (`stageB/RESULT.md`). The circles are
  bit-identical. Apart from $E_v$ at round-off level, RK differs most: up to $4.4\times10^{-4}$ <!-- src: logs/gate/stageB/RESULT.md#line:| rk_h32_g0p5 | E_s !pick=2 --> relative, in
  `rk_h32_g0p5`'s $E_s$ (band $1.3\times10^{-3}$<!-- src: logs/gate/stageB/RESULT.md#line:| rk_h32_g0p5 | E_s !pick=3 -->).
- **After the CG stop** (`e7a7ff2d02b`): `rk_h32_g0p5` (16 events) and the circles ×4 are byte-identical to their
  stage B output (`logs/gate/review/bitcheck_e7a7ff2.log`).
- **The in-plane normal** (`1f2cb0bd137`, `logs/gate/inplane/`) against stage B, same `.case` and mesh:
  - The circles ×4 are byte-identical in every frame: they have no $\phi$ equation.
  - The slab, Zalesak and the drop move $E_r$ by at most $3\times10^{-6}$ relative and $E_s$ not at all.
  - $\lvert E_v\rvert$ moves at round-off, except on `slab_e0p10_g1` (V3 above).
  - Rider–Kothe changes where the $z$-mode grew (`rider_kothe/README.md` §3).

**Coverage** (`gcovr`, `-O0 --coverage`, develop's CPU build of the export `1f2cb0bd137`, `logs/gate/inplane/coverage/`:
circles $H=1/5$, $N=7$ to $\tau=0.5$, the three slabs, Zalesak ×2 and the drop ×2 for 300 steps, RK $H=1/32$ to
$t=1.1$ with two events, the unit and line tests, all with rc 0, and the eleven guards, each stopping with its own
message): 606<!-- src: logs/gate/inplane/coverage/module_uncovered.txt#line:common/psi_cdi.f90 !pick=1 --> of 608<!-- src: logs/gate/inplane/coverage/module_uncovered.txt#line:common/psi_cdi.f90 !pick=0 --> module lines, 259<!-- src: logs/gate/inplane/coverage/module_summary.txt#line:common/psi_cdi.f90 !pick=1 --> of
314<!-- src: logs/gate/inplane/coverage/module_summary.txt#line:common/psi_cdi.f90 !pick=0 --> branches. The two lines left are the SVV self-checks (constants, symmetry), which no
input reaches; U1 tests the operator directly. The in-plane cut's `ndir` = 3 side is never taken: no case is 3D. Device branches are compiled out on the CPU build; the GPU stage A runs
exercise them.

**Debug build** (`-O0 -g -fcheck=all,no-bounds -ffpe-trap=invalid,zero,overflow -Wall`): circles, the three slabs,
the drop, Rider–Kothe through two events and the tests run with no runtime error and no FP trap. The only
warnings are Neko's fixed hook signatures (an unused `time`).
- **Bounds checking stays off.** Every host loop uses Neko's linear indexing `f%x(i,1,1,1)` with `i` up to the
  field size, which `-fcheck=bounds` rejects at the first loop. A real bounds check needs those loops rewritten.

**Upstream checks:** develop's `contrib/validate_case_schema.py` (30 <!-- src: logs/gate/schema_check_1b38d29a0a9.txt#line:Validated --> of 30 `.case` files OK at `1b38d29a0a9`),
`mesh_checker` on every mesh, and flinter (module 9.92<!-- src: logs/gate/flint_scores_8661457.txt#line:psi_cdi.f90 -->).

**What nothing shows yet:**
- single precision (needs an sp build); $\delta$ is then below $\phi$'s round-off (§3);
- that Eq. (44) converges in $\tau$: there is no residual measure, only a step count;
- a cross-machine check (Arrhenius);
- the re-initialization event path bit for bit beyond one run: only `rk_h32_g0p5` (one mesh, $\gamma=0.5$, GPU)
  reaches an event in stage A; the other eight RK runs stop before the first (`stageA/RESULT_rk__686f6753cec.md`);
- the $t=0$ map itself in stage A: its reference has the same expression patched in, so stage A checks the wiring
  (`STATUS.md`, "Independent review", caveat 2). U8 is the only check of the map;
- `post/` by tests of its own: it is verified only by agreement with Saini's logged values (`STATUS.md` row 0b.2,
  `saini/*.json`), his Zalesak and drop logs, and the recomputed old references (`refs/TABLE.md`).

## 9. The error norms

Saini's Eqs. (79)–(81) as printed, by `post/norms.py`:
- $E_r=\int|\phi-\phi_e|/\int\phi_e$, the relative $L^1$ error.
- $E_v=(\int\phi-\int\phi_0)/\int\phi_e$, the volume error.
- $E_s$: the area that crossed the 0.5 contour, over twice the exact perimeter times the enclosed area.
- **Worst violation:** $\max(\phi-1,-\phi,0)$ over every output frame.
- **Rider–Kothe:** $E_s$ against the marker-advected exact interface at the frame's time; $E_r$, $E_v$ against
  the disk.
- **Saini's code** divides all three by the area *outside* the disk. Rescoring his dumps with `post/` reproduces
  his logged `ls_relerr` to $4\times10^{-7}$ <!-- src: logs/gate/STATUS.md#line:his logged `ls_relerr` within -->
  relative at $H\ge1/64$ and $3\times10^{-6}$ <!-- src: logs/gate/STATUS.md#line:his logged `ls_relerr` within --> at
  $1/128$ (single-precision dumps), and ours over his is 13.02–13.14 <!-- src: logs/gate/STATUS.md#line:ours/his = --> for $E_r$.
  Every comparison here uses ours.
- **`redistance_circles`** uses Eq. (84) with $\int\psi_e$ only: $E_r=\int|\psi-\psi_e|/\int\psi_e$.
- Each metric is taken at the frame nearest $T$, against the exact shape at that frame's own time.
