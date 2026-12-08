# What is open

Settled results live in the case READMEs and `METHOD.md`; rules in `/CLAUDE.md`. A finished item leaves this file.
Records: `logs/gate/STATUS.md` (this branch); the old branch's are under
`/lscratch/sieburgh/code/neko-multiphase-psi-transport/examples/*/logs/` (read only).

## 1. After the $\psi(0)$ offset $\delta=e^{-25}$

The map is settled (`METHOD.md` §3). Left open by that work (`logs/t0_investigation/STAGE4.md`):
- **Rider–Kothe $z$-spread** is higher than the old build's: 0.20 <!-- src: logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.zspread --> against
  0.13 <!-- src: logs/gate/refs/rk_h64_g0p5.json#zspread --> at $H=1/64$, $\gamma=0.5$; 0.055 <!-- src: logs/gate/stageB/scores/dev/rk_h128_g1.json#atT.zspread -->
  against 0.034 <!-- src: logs/gate/refs/rk_h128_g1.json#zspread --> at $H=1/128$, $\gamma=1$. $\phi$'s solver tolerance
  ($10^{-6}$ absolute, two Jacobi CG iterations) sets it; why the map raises it is not explained. Tightening the
  tolerance changes committed `.case` files: ask the user.
- **The reseed's far-field floor:** an event's $\psi$ levels off at about $\pm47\varepsilon$
  <!-- src: logs/t0_investigation/STAGE1.md#line:Measured: 34.73ε and 47.32ε !last --> at $H=1/128$, with
  $\nabla\psi=0$. The $\delta=10^{-100}$ map grew a $\phi<0$ pocket on it and diverged at $H=1/128$, $\gamma=1$. With
  $e^{-25}$ that run completes and no pocket formed to $t=2.4$, the only far-field probe. A latent risk of reseeding
  from $\phi$.
- **Single precision:** $\phi$'s round-off near 0 is then about $6\times10^{-8}$, above $\delta$, so the map steps by
  about $8\varepsilon$ at the knee. Untested; a precision-aware $\delta$ would fix it.

## 2. Re-distancing from the reseed fails on the slab at $N=10$

Why every case starts from the map. Building $\psi_0$ by the reseed and Eq. (44) (Saini's Algorithm 1, line 2):
- round-off spread across the slab's identical 1D rows grows from $5\times10^{-16}$ to $2.6\times10^{-2}$ <!-- src: logs/gate/STATUS.md#line:2.6e-2 by pseudo-step --> by
  pseudo-step 69<!-- src: logs/gate/STATUS.md#line:2.6e-2 by pseudo-step -->, then the interior flips sign at about step 73<!-- src: logs/gate/STATUS.md#line:2.6e-2 by pseudo-step -->, and the guard keeps the flipped nodes;
- ruled out, one change each: the step size, the normal's $y$/$z$ parts, an off-node interface, a broader SVV;
- the same slab at $N=5$, $H=0.05$ <!-- src: logs/gate/STATUS.md#line:the same slab at N = 5 on H = 0.05 --> (same node spacing) builds cleanly. The order is what matters.
- **Untested:** whether the same growth is behind Rider–Kothe's loss of boundedness at $N=6$ (item 3).
- Record: `logs/gate/STATUS.md`, "Diagnosis"; the instrumented copy was a session scratch file.

## 3. Rider–Kothe

- **$\phi$ leaves what $\psi$ implies at $N=4$ and 6, and at $H=1/32$** (`rider_kothe/README.md` §3, against his code).
  $N=6$ at $\gamma=0.5$ diverges at $H=1/32$ and 1/64; $\beta=32/\pi$ leaves $[0,1]$ by 1.3 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h64_n6_b10.worst --> to 2.2<!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n6_b10.worst -->; $H=1/32$, $N=4$
  reaches 0.55 <!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h32_n4_g0p5.worst --> on the retracting tail. At the bad nodes $\phi$ is far from what $\psi$ implies. At $H=1/128$ every $N$
  stays within $6.4\times10^{-3}$<!-- src: rider_kothe/logs/saini_cmp/scores.json#rk_h128_n6_b10.worst -->. Not diagnosed. On the old branch no single change fixed $N=6$: EXT3, $\gamma=1$, half
  the $\Delta t$, the Eq. (44) SVV at $N/6$. Not yet looked at: the compression with a sixth-order normal; the first
  event; $\phi$'s solver tolerance ($10^{-6}$ here, §1).
- **The $E_s$ rate gap** from $H=1/64$ to 1/128, rechecked on develop (`rider_kothe/README.md` §3): at fixed
  $\gamma=0.5$ ours falls 3.5×<!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p5.json#atT.E_s; b=logs/gate/stageB/scores/dev/rk_h128_g0p5.json#atT.E_s -->, his 7.4×<!-- src: =a/b; a=logs/gate/validation/validation.json#rk.cv64n5.his.E_s; b=logs/gate/validation/validation.json#rk.cv128n5.his.E_s -->; at $\beta\approx10$ ours falls 6.7×<!-- src: =a/b; a=logs/gate/stageB/scores/dev/rk_h64_g0p1.json#atT.E_s; b=logs/gate/stageB/scores/dev/rk_h128_g0p05.json#atT.E_s -->. Whether $\beta\approx10$ should replace
  $\gamma=0.5$ as the shipped rule is the user's call.
- **A re-initialization interval of 0.25 diverged** at $t=5.69$ after 22 events <!-- src: e5275e4898d:NEXT_SESSION.md#line:diverges** at $t=5.69$ after 22 events --> (old branch), inside his range
  0.01–0.5<!-- src: e5275e4898d:NEXT_SESSION.md#line:diverges** at $t=5.69$ after 22 events -->. Find the mechanism before any interval below 0.5 is used.
- **Saini's Fig. 16** ($H=1/128$, $N=4$–6 line plot) was reproduced on the old branch only
  (`rider_kothe/evidence/rider_saini45_fig16.png`), not with this code's $\psi(0)$. His **Table 3 pairs** (equal GLL
  count, $N=3$ against $N=7$) are not run.
- **$\lambda$'s time level:** the diffusion reads $\Gamma$ at $t_{n+1}$, the compression at $t_n$ (`METHOD.md` §2).
  Documented, not aligned.

## 4. The method

- **No convergence measure for the $\tau$ solve:** a fixed step count. A residual on the compression band
  ($\phi(1-\phi)>10^{-4}$) would be one.
- **`svv_psi` implicit**, as Saini's (in the Helmholtz operator). Ours is explicit, limited by $\Delta t\,\rho\le0.4$.
- **Kinks on element faces:** where neighbouring elements' slopes are $-1$ and $+1$ (a cone apex, the crease
  between the circles) the averaged gradient is 0, so the normal and $\operatorname{sgn}\psi\,|\nabla\psi|$ read
  "too shallow" there. No form was found on the old branch that is right at a face V, a vertex apex and elsewhere
  (`git show e5275e4898d:REDISTANCING.md`, §5.7).
- **V1 fails its preregistered bar** (`METHOD.md` §8): about 5.5× <!-- src: =(a/b)**0.25; a=logs/gate/v1_ext_8661457484f.txt#line:N=8 !last; b=logs/gate/v1_ext_8661457484f.txt#line:N=16 !last --> per step of 2 in $N$, not 10×. The reference is not
  the limit. Why the rate is slower than predicted is open.
- **V3 fails on `slab_e0p10_g1`** (`METHOD.md` §8): $\lvert E_v\rvert=2.26\times10^{-9}$<!-- src: logs/gate/stageB/scores/dev/slab_e0p10_g1.json#atT.E_v!abs -->, above 10× $\phi$'s tolerance,
  and over 100× the old exact-distance run's $1.9\times10^{-11}$<!-- src: logs/gate/refs/slab_e0p10_g1.json#E_v -->. Not the map's plateau: it was as large at
  $\delta=10^{-100}$. The other two slabs pass.

## 5. The $(\varepsilon/H,\gamma)$ map on Arrhenius

On `eriksie/psi-transport/sweep` (`sweep/`, `env/arrhenius-cuda.sh`, untested). At local $|\mathbf u|$ and the
$t=0$ map.
- **Rebase first:** the branch is off `e2258c851b9`, before $\delta=e^{-25}$ (`747749f3226`) and the `post/` contour
  fix (`a1064f78a01`: a contour in several pieces got a chord between them). Its `measure_sweep` and the old
  pilots' $d_{\rm mean}$, $d_{\max}$ may carry that chord.
- **The cross-machine check first:** two gate cells on Arrhenius inside their `envelope/BANDS.md` band, against this
  branch's own runs. The old Zalesak pilots ran a uniform $u_{\max}$ in `svv_psi`, so comparing with them mixes code
  and machine.
- Then the full grid: Zalesak and the drop, $N=5$, 6, 7. $E_s$ counts boundary nodes at even $N$; use the contour's
  mean distance across $N$.

## 6. Checks not done

- **Single precision:** needs an sp build of Neko (and see item 1).
- **Bounds checking** stays off (`METHOD.md` §8). A real check needs the host loops rewritten from linear
  `f%x(i,1,1,1)` to four indices or a rank-1 pointer.

## 7. For a second email to the authors (ask the user first)

- the guard's round-off sensitivity at low $N$ (`redistance_circles/README.md` §4);
- his pair of runs with and without the guard;
- the $25H$ extent in his code against the printed $2.5H$;
- the outside-area normalisation of `ls_relerr`.
