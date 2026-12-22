# ψ-CDI method investigations: the analysis plan

## Context
Investigations of the ψ-CDI method, each split into small todos. A todo has a question, an exact configuration, a metric and its source file, a prediction written before any run, a cost and its dependencies. The aim is analysis of our method, not new features. The checklist is [`TODOs.md`](TODOs.md); this file holds the reasoning, facts and predictions behind it.

**Branch:** `eriksie/psi-transport/main` (Neko develop). Module: `examples/psi_cdi/common/psi_cdi.f90`.
**Reference runs:** GPU costs below are from the step timers of `rider_kothe/logs/gate/dev/` (gitignored, local; RTX 3090, commit 747749f3226). Those runs predate the in-plane compression normal (`1f2cb0bd137`). Compare new Rider–Kothe runs at H = 1/32 and 1/64 against the in-plane reruns, not against them (`logs/inplane/scores/` of the `inplane-normal` checkout): at H = 1/32, γ = 0.5 the worst violation went from 1.6e-2 to 1.7e-3 and $E_s$ from 0.0576 to 0.0541.
**Rules that apply throughout:** generated `.case` files go in a gitignored `logs/`; a validated change becomes THE code, with no toggle; no analytic distance for ψ; every number carries a source; figures use kthviz; $E_r,E_s,|E_v|$ are always reported together, with the worst violation.

### Overview and suggested order

| item | todos | new code | GPU cost (known) | waits on |
|---|---|---|---|---|
| 0 parameter sweep | 0.1–0.7 | rebase + docs | ≈ 14 + 30 + 67 GPU-h (Arrhenius) | Arrhenius build |
| 1 extent | 1.1–1.6 | none (keys exist) | ~10 min + 3 min + 19 min | — |
| 3 map seed | 3.1–3.5 | small (seed option) | ~3 min (+ 20 min) | — |
| 2 trigger | 2.1–2.7 | $D_E$ logging, trigger | ~10 + 10 min + 20 min | 1, paper summary ✓ |
| 7 continuous relaxation | 7.1–7.4 | source term | ~7 min | 2.2, 3.2 |
| 5 surface tension | 5.1–5.9 | new case, CSF, κ from ψ | pilot measures it | — |
| 6 Couette + ST | 6.1–6.5 | new case | pilot measures it | 5.2, 1–2, 8.1 |
| 8 absolute lengths in events | 8.1–8.4 | none for 8.1–8.3 | ~25 min | — |

Order:
1. **Item 0** (0.1, 0.2, then the user pushes and clones on Arrhenius).
2. **Items 5–6**, surface tension. While the sweep runs, desk todos 5.1, 5.6, 6.1, then 5.2.
3. **Then items 1–3, 7 and 8.** Desk first (1.1, 3.1, 2.1); then 1.2–1.4 with 8.2–8.3, then 2.2, 3.2. 8.1 comes earlier, before the first case with events on a box that is not the unit square (5.7, 6.2).

Item 4 (γ against β) was dropped on 2026-12-11: β needs a prescribed flow's strain scale, which a translation lacks and a coupled flow does not know beforehand. Its text is in this file's history (`0f57edc6cc4`).

**The Rider–Kothe blow-up diagnosis is done** (`logs/rk_blowup/FINDINGS.md`, local). The cause was a spurious z-mode of the one-element-thick slab, fed through $n_z$ in the compression, and the in-plane normal removes it. It does not implicate the far-field floor. The old reseed-floor pocket is a different, in-plane route, and that diagnosis did not test it.

**Closing a todo:** state its prediction next to the measured value; put results only in the case README, with source tags (`tests/check_docs.py`). Runs come from git exports (`verify_commit.sh`). Run the `claim-auditor` agent before a status claim lands in the docs.

---

## Item 0 — The full (ξ = Nε/H, γ/u_max) parameter sweep (first task)
**Decided.** First task, before surface tension. It runs on Arrhenius from a clone of the sweep branch. N = 5 first, then 6 and 7. No local pilot rerun. The old branch's small sweep (pilots at N = 5, 6, 7) must be on the new branch with clean docs.

### Todos

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 0.1 | Bring the sweep branch up to main | rebase `eriksie/psi-transport/sweep` (`sweep/`, `env/arrhenius-cuda.sh`) onto main `1b38d29a0a9`; fix base-case paths (old manifests name `examples/zalesak_disk/zalesak.case`; main ships `zalesak_e0p2449_g0p5.case`); `measure_sweep.py` through main's `post/` (contour fix `a1064f78a01`) | `gen_sweep.py full` into the scratchpad: 112 cells; the N = 5 cell ε/H 0.2449, γ 1/2 differs from the shipped case only in mesh path and output dir; `measure_sweep.py` on main's gate frames matches `score.json` | — | dev time | — |
| 0.2 | Document the old small sweep on the new branch | `sweep/README.md`: one section "Pilots (old code)": grid, the 1D surrogate and M-matrix finding (Mirjalili's bound reproduced at N = 1, empty at N = 5), the pilot verdicts at N = 5, 6, 7, the cross-N summary, cost per cell; labelled: exact ψ(0), uniform $u_{\max}$ in `svv_psi`, not cell-for-cell comparable with main. Sources: old checkout `examples/zalesak_disk/logs/sweep_n{5,6,7}_2026-11-06/PREREGISTERED.txt`, `sweep_full_2026-11-07/ARRHENIUS_SWEEP.md`, `pilots/*.csv`. Delete superseded text | `claim-auditor` on the README; `tests/check_docs.py` source tags | — | dev time | 0.1 |
| 0.3 | Cross-machine check (two cells, optional) | Arrhenius: gate cells Zalesak ε/H 0.2449 γ 0.5 and drop ε/H 0.2449 γ 0.5 at N = 5 | inside `logs/gate/envelope/BANDS.md` | inside the bands | ~15 min GPU | 0.1, user push |
| 0.4 | The N = 5 map | full grid, 112 cells, job array over `dirlist.txt`; `measure.slurm` on a CPU node | `results.csv`: $E_r,E_s,E_v$, worst, zspread, $d_{mean},d_{max},d_{mean0}$ | edge as `surrogate_map_N5.txt` (bounded ≤ 1e-6 from ε/H 0.2449 at γ ≥ 1/4, 0.3302 at γ ≥ 1/8, 0.4451 everywhere); drop $d_{mean}=d_{mean0}$ within 2 % at ε/H ≥ 0.2449; best bounded Zalesak cell at ε/H 0.1817–0.2449, γ ≤ 1/4 (pilot: 0.2449, 1/8) | ≈ 14 GPU-h (RTX 3090 equivalent) | 0.1, 0.3 |
| 0.5 | Maps and results | `heatmap.py`: worst, $E_s$, $d_{mean}/H$ per case; results into `zalesak_disk/README.md` and `advecting_drop/README.md`, figures into `evidence/` (kthviz) | — | — | 0 | 0.4 |
| 0.6 | N = 6 and 7 | same grid; compare across N by $d_{mean}$ ($E_s$ quantised at even N) | as 0.4 | the edge moves down ~1 row from N = 5 to 6, less from 6 to 7 (surrogate, old NEXT_SESSION B.1) | ≈ 30 + 67 GPU-h | 0.5 |
| 0.7 | External checks | desk: edge vs prediction; mass to round-off; no z-variation; diagonal vs axis-aligned drop | — | — | 0 | 0.6 |

Every sweep cell has H = 1/50 and a flow that does not strain the interface. Whether the bounded edge on ξ carries over to another H and to a strained flow (Rider–Kothe) is checked separately: `logs/transfer/PREREGISTERED.txt` (gitignored, local).

### What exists (branch `eriksie/psi-transport/sweep`, 2 commits on `e2258c851b9`)
- `47d6484f91a` `sweep/` tooling: `gen_sweep.py`, `run_sweep.sh`, `measure_sweep.py`, `heatmap.py`, `surrogate1d.py`, `measure.slurm`, `pilots/`, `surrogate_map_N{5,6,7}.txt`; `6fcbac1f801` `env/arrhenius-cuda.sh` (untested). README: `sweep/README.md` on that branch.
- Grid (README "The grid"): Zalesak (T = 2) and the diagonal drop (T = √2); H = 1/50, 50×50×1; ξ = Nε/H ∈ {0.5, 0.674, 0.9085, 1.2245, 1.651, 2.2255, 3.0} at every N (ε/H 0.1–0.6 at N = 5; why: `sweep/README.md` § Why ξ); γ/u_max ∈ {1/32 … 2} (7 values, ×2); 7 repeat cells per case at Δt × 0.99875; 112 cells per N. BDF3, dealias, `reinitialize` false, `svv_psi` c0 0.1, φ tolerance 1e-12. One Δt per N, compression number ≤ 0.0473 < `C_COMP_MAX` 0.05.
- Measures: $E_r,E_s,E_v$ (Eqs. 79–81, `post/norms.py`), worst overshoot, zspread, $d_{mean},d_{max}$ (in H), $d_{mean0}$ (the t = 0 floor). $E_s$ is quantised at even N (memory `even-n-es-node-count`): use $d_{mean}$ across N.
- **Prediction already written:** `surrogate_map_N5.txt` (1D model): worst ≤ 1e-6 needs ε/H ≥ 0.2449 at γ/u_max ≥ 1/4, ε/H ≥ 0.3302 at γ ≥ 1/8, ε/H ≥ 0.4451 everywhere; ε/H = 0.1 is never bounded (worst 1.1e-2–7.9e-2).
- Old 3×3 pilots (`pilots/pilot_N5.csv`): **ran with the exact ψ(0)** (old user file default `psi_init = exact`). They are obsolete as a reference for main. Against the surrogate, Zalesak N = 5: ε/H 0.1 unbounded as predicted (worst 0.031 at γ 1/8; γ 2 diverged at t = 0.31); ε/H 0.2449 more bounded than predicted (3.9e-9 vs 3.7e-5 at γ 1/8).
- docs branch `NEXT_SESSION.md` §5 (`claude/psi-transport-docs-93778b`): rebase first (before δ = e^-25 `747749f3226` and the contour fix `a1064f78a01`, a chord between contour pieces); cross-machine check first (two gate cells on Arrhenius inside `logs/gate/envelope/BANDS.md`); then the full grid at N = 5, 6, 7.
- Cost per cell on main (gate dev runs, RTX 3090, N = 5, ε/H 0.2449): Zalesak 642–671 s, drop 234–245 s (`time.log`). The old pilots took 913 / 328 s at N = 5, 1936 / 748 at N = 6, 4351 / 1492 at N = 7 (`pilots/timing_N*.txt`). Scaling main's N = 5 time by the pilots' N-ratios: one N = 5 grid ≈ 56 × (660 + 240) s ≈ 14 GPU-h; N = 6 ≈ 30 GPU-h; N = 7 ≈ 67 GPU-h (RTX 3090 equivalent).
- Arrhenius: aarch64 GH200 nodes, build on a GPU node (memory `arrhenius-notes`, `../Rostam/ARRHENIUS.md`). The branch must be pushed before remote runs: the user does that, not an agent.

---

## Item 1 — Redistancing extent (25H vs 2.5H)

**Decided.** Scope: extent sweep at width 0.25 + the paper's pair. Benchmark: RK H=1/32, then H=1/64. Metrics: $E_r,E_s,|E_v|$ at T=8, wall time per event, contour figure.

### Todos

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 1.1 | How far do the waves travel per extent at width 0.25? Which extent covers $9.21\varepsilon$? | desk: $\tau$-integral of $\tanh(\psi/0.5)$ from the seed plateau, per RK cell (H = 1/32, 1/64, 1/128; N = 5) | table: extent → wave distance / H vs 1.84H | 25H ≤ 5.8H (covers); 12.5H borderline; 5H and 2.5H do not | 0 | — |
| 1.2 | Does a shorter extent change the shape outcome at width 0.25? | `rk_h32_g0p5.case` (N=5, γ=0.5, interval 0.5, seed 0.1, w 0.25), `extent_h` ∈ {12.5, 5, 2.5}; 25 = gate run `gate/dev/rk_h32_g0p5` | $E_r,E_s,|E_v|$ at T=8 + worst bound, `score.json` (`post/score.py`); event wall time from `run.log` step summaries (awk) | 12.5: within 10 % of 25. 5, 2.5: $E_s$ up > 10 % (outer band keeps seed normals) | 3 × ~190 s GPU ≈ 10 min | 1.1 |
| 1.3 | Does the paper's configuration match Saini's code? (H1-a) | same case, `extent_h` = 2.5, `sign_width` = ε = 0.00625 | as 1.2 | within 10 % of 25H/w 0.25 if H1-a holds; worse ⇒ the width does more than set the speed | ~180 s GPU | 1.1 |
| 1.4 | Does the best short extent hold at H = 1/64? | `rk_h64_g0p5.case`, best of 1.2/1.3; 25 = gate run `gate/dev/rk_h64_g0p5` | as 1.2 | the H=1/32 ranking holds; gain ≈ 5.5 % wall | ~1150 s GPU | 1.2, 1.3 |
| 1.5 | What do we gain computationally? | from 1.2–1.4 timings + the cost table above | wall per event, event share, total wall | gain ≤ 0.9 × event share (12 % at 1/32, 5.5 % at 1/64); per-event cost ∝ extent | 0 | 1.2–1.4 |
| 1.6 | Figure | kthviz: φ = 0.5 contours at T=8 per extent vs exact disk; $E_r,E_s,|E_v|$ vs extent | `rider_kothe/visualize.ipynb` style | — | 0 | 1.2–1.4 |

**Dependency:** none. A shorter extent also lowers the far-field floor (0.231 → 0.058).
**Before 1.3:** at width ε the characteristic speed near the interface is about 1, so $\Delta\tau=H/(N+1)$ is a pseudo-CFL of $\Delta\tau/h_{\min}$ = 1.42 at N = 5. Item 8 has the record of what went wrong at width ε; run 8.2 beside 1.3.
**Side note (not a todo yet):** a pseudo-step costs ≈ 3 physical steps; `smoothed_sign` and the sign guard are host loops with device↔host copies every pseudo-step (`psi_cdi.f90:544-548, 647-653`). A device kernel may gain more than a shorter extent.

### Facts (sourced)

- Extent → steps: `nsteps = ceiling(extent_h * H / dtau)` (`psi_cdi.f90:688`). RK H=1/32: `dtau = 0.0052083 = H/6`, `extent_h = 25` (`rk_h32_g0p5.case:66-67`) → 150 pseudo-steps per event.
- Sign function re-formed every pseudo-step from the current ψ: `tanh(psi/(2*sign_width))` (`psi_cdi.f90:546,632`); host loop with device↔host copies, as is the sign guard (`:647-653`).
- Cost, gate dev runs, γ = 0.5 (awk over `run.log` step times):

| H | events | event wall [s] | one event [s] | physical step [ms] | pseudo-step [ms] | total [s] | event share |
|---|---|---|---|---|---|---|---|
| 1/32 | 16 | 26.6 | 1.66 | 3.48 | 11.0 | 200.5 | 13.3 % |
| 1/64 | 15 | 74.0 | 4.91 | 11.5 | 32.8 | 1222.7 | 6.1 % |
| 1/128 | 16 | 290.5 | 18.1 | 43.8 | 121 | 8842.7 | 3.3 % |

- Share ∝ H: pseudo-steps per event are fixed (150), physical steps ∝ 1/H. A pseudo-step costs ≈ 3 physical steps.
- Upper bound on the gain from 25H → 2.5H on RK: 0.9 × share = 12 % / 5.5 % / 3 %.

**What the paper says** (paper-lookup, JCP PDF pages):
- 2.5H is a *distance the characteristics travel*, set as a step count: $N_{tls}=2.5H/\Delta\tau_{tls}$ (p12, §3.3); "iterated until the characteristic waves travel a distance of 2.5H from the interface" (p21, §4.5). Purpose: smooth band normals, not $|\nabla\psi|=1$ (p9).
- $\Delta\tau_{tls}=H/(N+1)$ (p12) → $N_{tls}=2.5(N+1)$ = 15 at N = 5. We run 150.
- Paper's sign width is the interface width: $\operatorname{sgn}\psi=\tanh(\psi/2\epsilon)$, $\epsilon=\xi H$ (Eq. 46, p9). Our `sign_width` = 0.25 absolute = Saini's code (memory `epsilon-must-be-absolute`: he confirmed 0.25L as intended).
- RK interval $\Delta t_{tls}=0.5$, including t = 0 (p21).

**Why the two go together.** The characteristic speed is $|\operatorname{sgn}\psi|$, not 1.
- Seed plateau $\pm r_f/2=\pm0.05$. With $w=0.25$: $|\operatorname{sgn}\psi|\le\tanh(0.05/0.5)=0.10$ at the start, rising toward $\tanh(d/0.5)$ as ψ relaxes.
- So 25H of pseudo-time at $w=0.25$ moves the waves at most 5.8H (plateau-speed bound, $\int\tanh(\psi/0.5)\,d\tau$ with the plateau's own growth; slower near the zero set); 2.5H moves them ≤ 0.27H. With $w=\epsilon$ the speed is ≈ 1 and 2.5H moves them 2.5H.
- Hypothesis H1-a: Saini's code (25H, $w=0.25$) ≈ the paper (2.5H, $w=\epsilon$) in wave distance.
- The compression term reads **n** out to $9.21\varepsilon$ (memory `redistance-band-criterion`) = 1.84H on RK ($\varepsilon=H/5$).
- Far-field floor: flat seed grows as $\partial_\tau\psi=\tanh(\psi/0.5)$ → 0.231 at 25H, 0.058 at 2.5H (H = 1/32; numerical integral).

---

## Item 2 — Reseed trigger (drift functional)
**Decided.** Diagnose first (log the functional), then a threshold trigger. Satheeshchandran et al. (JCP 2026) is paywalled; its Eq. (19) is summarised in `references/satheeshchandran_2026.md` (gitignored, local).

### Todos

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 2.1 | Fix $D$: $D_E$ (Eq. 19 mapped, below), with $D_A$ as the cheap cross-check; pick $\epsilon_\delta$ | desk | $D$ in our symbols, units of H, device cost | — | 0 | paper summary ✓ |
| 2.2 | Log $D$ | code: every `LOG_EVERY` (100) steps, before and after each event, one log line; unit test on a known offset (circle, ψ shifted by $s$ ⇒ $D=s$) | — | negligible cost (two `field_glsc3`) | dev time | 2.1 |
| 2.3 | How does drift grow between events, and is the fixed interval wasteful? | `rk_h32_g0p5.case` + logging, `reinit.interval` ∈ {0.5, 1, 2} (diagnostic, not comparison rows) | $D(t)$ from `run.log`; $E_r,E_s,|E_v|$ at T=8, `score.json` | drift rate ∝ $|\cos(\pi t/T)|$ (velocity scale, `rider_kothe.f90:57`): fast near t = 0 and 8, slow near t = 4 ⇒ events in the middle are cheap to drop | 3 × ~200 s GPU ≈ 10 min | 2.2 |
| 2.4 | Threshold | desk, from 2.3: $D_{\rm th}$ = $D$ just before events in the interval-0.5 run (its max or a quantile), in units of H | $D_{\rm th}/H$ | ≈ 0.1H (guess; set from data) | 0 | 2.3 |
| 2.5 | Does a threshold trigger match interval 0.5 with fewer events? | code: trigger on $D>D_{\rm th}$; RK H=1/32 at 2–3 values of $D_{\rm th}$ | events count, event times; $E_r,E_s,|E_v|$ at T=8; total wall | same $E_s$ (±5 %) with ~30 % fewer events, clustered near t = 0 and 8 | 3 × ~190 s GPU ≈ 10 min | 2.4 |
| 2.6 | Does $D_{\rm th}/H$ transfer across H? | RK H=1/64, best $D_{\rm th}/H$ | as 2.5 | holds if $D$ scales with H | ~1200 s GPU | 2.5 |
| 2.7 | Figure | kthviz: $D(t)$ with event markers for each interval/threshold; $E_s$ vs events count | notebook | — | 0 | 2.3, 2.5 |

**Dependencies:** item 1 (extent sets what an event fixes). Per memory `validated-fix-no-toggle`, a validated trigger replaces `reinit.interval`, not a switch beside it.

### Facts
- Trigger now: `time%t >= reinit_next`, then `reinit_next += reinit.interval` (`psi_cdi.f90:822-826`); RK 0.5 (paper p21).
- Already logged per event (`psi_cdi.f90:767-795`): band $|\nabla\psi|$ before/after, and $\|\delta\mathbf n\|$ = un-normalised $\ell^2$ sum over nodes with $\phi(1-\phi)>10^{-4}$ (~35k nodes at H=1/32). Gate H=1/32: grows 52 → 171 over events 1–16; not a per-node or per-area measure.
- `post/norms.py:96` `contour_distance`: $(d_{mean},d_{max})$ in units of H between two resampled curves (host, matplotlib contours); scoring only.

### Eq. (19) (from `references/satheeshchandran_2026.md`)
- $E=\int_\Omega(\Psi-\psi)^2\,\delta_\epsilon(\psi)\,d\Omega$ (p5). Their ψ = log map of φ (Eq. 12, = our t = 0 map); their Ψ = level set from an advected reference map (our transported ψ plays that role). $\delta_\epsilon$: cosine delta, support $|\psi|\le1.5\Delta x$ (Eq. 14, p4).
- **Not a trigger in the paper:** $E$ is never evaluated; its functional derivative is a continuous relaxation source on the reference map (Eq. 24, $\kappa^*=1$, every RK stage, p9). No threshold, no re-initialization schedule.
- No normalisation, units or $E(t)$ plots (summary §3, §5).
- **Our mapping:** $\psi_\phi=\varepsilon\ln\frac{\tilde\phi+\delta}{1-\tilde\phi+\delta}$ (clipped φ, as item 3),
$$D_E=\sqrt{\frac{\int(\psi-\psi_\phi)^2\,\delta_\epsilon(\psi_\phi)\,dV}{\int\delta_\epsilon(\psi_\phi)\,dV}}\quad\text{(a length; report }D_E/H).$$
- Cost: the map's `log` is a host loop today (`psi_cdi.f90:724-727`); every 100 steps it is cheap next to a step. Two `field_glsc3` sums.
- $D_E$ sees both the zero-set offset and $|\nabla\psi|\ne1$ inside the support; $D_A$ sees only the offset.

### Candidate functionals (before Eq. 19 was read)
- **A, zero-set offset:** $D_A=\dfrac{\int\phi(1-\phi)\,|\psi|\,dV}{\int\phi(1-\phi)\,dV}$ — mean $|\psi|$ on φ's interface ≈ mean distance between the two interfaces where ψ is a distance. Divide by H.
- **B, profile mismatch:** $D_B=\dfrac{\int\big(\phi-\tfrac12[1+\tanh(\psi/2\varepsilon)]\big)^2dV}{\int\phi(1-\phi)\,dV}$ — offset and $|\nabla\psi|\ne1$ together.
- Both are two weighted volume integrals: `field_col3` + `field_glsc3(f, w, B)` (`src/math/field_math.f90:536, 752`), device-capable; no host copy.

## Item 3 — Seed for events
**Decided.** One variant: S1 = clipped map seed, same sign function ($w$ = 0.25), 25H. Clip $\tilde\phi=\min(\max(\phi,0),1)$; guard unchanged.

### Todos

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 3.1 | What does S1 change in the event, before any run? | desk (numbers below) | plateau speed, wave distance, far-field floor, S0 vs S1 | see table below | 0 | — |
| 3.2 | Implement S1 | code: event seed = the t = 0 map loop (`psi_cdi.f90:724-727`) on $\tilde\phi$; experimental, not shipped (memory `validated-fix-no-toggle`: it becomes THE code only if validated) | unit test: map of an exact clipped profile, φ < 0 node → −25ε, no NaN | — | dev time | 3.1 |
| 3.3 | Does the map seed change the shape outcome? | `rk_h32_g0p5.case` (N=5, γ=0.5, interval 0.5, w 0.25, 25H) with S1; S0 = gate run `gate/dev/rk_h32_g0p5` | $E_r,E_s,|E_v|$ at T=8 + worst bound, `score.json`; wall per event | within 10 % of S0: after 25H both bands are close to a distance. Better ⇒ the slow S0 waves limit the build. Worse ⇒ the paper's oscillation warning (clipped φ noise near 0/1 on the plateau) | ~200 s GPU | 3.2 |
| 3.4 | Does it hold at H = 1/64? | `rk_h64_g0p5.case` with S1, only if 3.3 differs by > 10 % | as 3.3 | — | ~1200 s GPU | 3.3 |
| 3.5 | Figure | kthviz: φ = 0.5 contours at T=8, S0 vs S1 vs exact; ψ after one event along a cut | notebook | — | 0 | 3.3 |

Desk numbers (3.1), H = 1/32, $w$ = 0.25, numerical integral of $\partial_\tau\psi=\tanh(\psi/0.5)$ from the plateau:

| seed | plateau | plateau speed | floor at 25H | floor at 2.5H | wave distance at 25H (plateau bound) |
|---|---|---|---|---|---|
| S0 $0.1(\phi-\tfrac12)$ | ±0.05 | 0.10 | 0.231 | 0.058 | 5.8H |
| S1 map | ±25ε = ±0.156 | 0.30 | 0.602 | 0.182 | 14.3H |

**Dependencies:** S1 raises the far-field floor (0.231 → 0.602); item 1 (a map seed may allow a shorter extent: a later todo if 3.3 is within 10 %).

### Three separate things
| piece | role | code now | paper |
|---|---|---|---|
| seed $\psi_0$ | initial condition of the redistancing solve | $r_f(\phi-\tfrac12)$, $r_f$ = 0.1 (`psi_cdi.f90:668-677`) | Eq. 47, $r_f$ = 0.1 (p9) |
| sign function $S$ | source and speed: $\partial_\tau\psi+S\,\mathbf n\cdot\nabla\psi=S$ | $\tanh(\psi/2w)$, re-formed each pseudo-step from current ψ, $w$ = 0.25 (`:546, 632`) | Eq. 46, $w=\epsilon$ (p9) |
| guard | node keeps $\psi^n$ if its sign disagrees with $\operatorname{sgn}(\phi-\tfrac12)$ | `:649-652, 697` | not in the paper (Saini's code) |

### Why the seed scale matters (w = 0.25)
- Speed at the plateau: $|S|=\tanh(r_f/4w)$ = 0.10 at $r_f$ = 0.1.
- Far-field floor: where φ is flat, $\partial_\tau\psi=\tanh(\psi/2w)\approx\psi/2w$ ⇒ $\psi=\tfrac{r_f}{2}e^{\tau/2w}$ = 0.239 at 25H (H = 1/32), 0.074 = 47ε at H = 1/128 (matches the ±47ε floor in memory `psi-t0-inverse-tanh`).

### The map as a seed
- $\psi_0=\varepsilon\ln\frac{\phi+\delta}{1-\phi+\delta}$, $\delta=e^{-25}$ (`:725-726`): the distance in the band (error ~2e-9ε at 5ε), plateau ±25ε (= ±0.156 at H = 1/32). It covers the 9.21ε compression band already.
- Plateau speed with $w$ = 0.25: $\tanh(0.156/0.5)$ = 0.30, 3× the current seed.
- **NaN risk:** φ undershoots at events; $\phi<-\delta$ gives log of a negative. Gate worst φ: −2.4e-2 (H=1/32), −3.2e-3 (1/64), −1.3e-3 (1/128) (`bnd` lines). Needs $\tilde\phi=\min(\max(\phi,0),1)$.
- **Paper's warning** (p9): the direct inverse map (Shukla; Waclawczyk) "is quite susceptible to spurious oscillations"; the paper does not use it.
- With $\psi\approx d$: $\tanh(\psi/2\varepsilon)=2\phi-1$ for the CDI profile. So $S=2\phi-1$, frozen during the event (φ is fixed), is the natural sign function for a map seed: device-only, no tanh host loop.

## Item 5 — Surface tension: static and oscillating droplet
### Decided
- **Static drop = the paper's §3.1** (spurious currents in a stationary drop; attributed to Mirjalili, Ivey & Mani 2019 in `../Rostam/examples/surface_tension_drop/main.cpp`; the old Neko notes say Mirjalili–Khanwale–Mani 2023: verify in 5.1). D = 0.4, 1×1 box, slip walls, equal ρ and μ, σ = 1, μ = 0.1, La = σρD/μ² = 12000 ⇒ ρ = 300. Measure $Ca=u_{\max}\mu/\sigma$ at $t^*=\sigma t/(\mu D)=250$ (t = 10) over a resolution series. DI uses $\varepsilon=\Delta x^{2/3}/\sqrt[3]{32}$. Paper: DI converges at ≈ first order, VOF ≈ second; the spurious-current rate equals the curvature-evaluation rate (Magnini et al. 2016).
- Γ: the past choice, $\Gamma=\gamma\,u_{\max}(t)$; Rostam's replication uses γ = 1 (`main.cpp:68, 178`; Γ = 0 on the first step) and matched the paper within 13 %. Log Γ(t). **Flag:** a static drop has $u_{\max}\approx0$ (only spurious currents), so Γ ≈ 0 there; it may need another velocity scale.
- Events: static drop none (ψ(0) from the map, transport only); oscillating drop yes.
- Metrics: $Ca$ at $t^*$ = 250 vs resolution; mass drift and worst violation.

### Todos (static drop)

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 5.1 | Exact paper setup and the SEM mapping | desk: which paper (verify), its Fig. 3 resolutions and Ca values; Δx ↦ H/N for the ε rule; dt (capillary limit $\sqrt{\rho\Delta x^3/2\pi\sigma}$) | spec table | — | 0 | — |
| 5.2 | Implement | code: `examples/psi_cdi/static_drop/`; φ and ψ by the module; $\kappa=-\nabla\cdot(\nabla\psi/|\nabla\psi|)$ via `unit_normal` (`psi_cdi.f90:398`) + gather-scatter; CSF $\sigma\kappa\nabla\phi/\rho$ as a user fluid source term (port from `spurious_currents.f90`); matched ρ, μ; diagnostics: $u_{\max}$, Γ, mass, bound | unit test: κ of a circle's ψ(0) = 1/R = 5 within an N-dependent tolerance | — | dev time | 5.1 |
| 5.3 | Pilot: cost and level | 40×40×1 el, N = 7 (past mesh), t = 10, GPU | Ca at $t^*$ = 250; wall time | Ca within 10× of the paper's DI at equal points across D; Γ ≈ $u_{\max}$ ≈ 1e-7, CDI effectively idle | to measure (past φ-normal runs: hours on 16 CPU ranks) | 5.2 |
| 5.4 | Convergence of Ca | 10, 20, 40, 80 el per direction, N = 7, ε rule from 5.1 | Ca vs points across D; observed rate; mass, worst | rate > 1 (ψ is smooth across faces, so κ converges faster than DI's first order) | from 5.3 timing | 5.3 |
| 5.5 | Figure | kthviz: Ca vs resolution with the paper's DI/VOF points; spurious velocity field at 40² | notebook | — | 0 | 5.4 |

Context only, not a comparison row (memory `no-phi-normal-or-gamma0-controls`): past φ-normal CSF on 40×40, N = 7 gave Ca 2.12e-8.

### Todos (oscillating drop: the past setup, Lamb period and damping, events on)

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 5.6 | Lamb targets | desk: 2D (cylinder) mode n = 2 with equal densities, $\omega^2=n(n^2-1)\sigma/((\rho_i+\rho_o)R^3)$ ⇒ T = 10.26 at σ = 1, ρ = 1, R = 2 (matches the past target); the viscous decay rate for this geometry, from a cited source | target table | — | 0 | — |
| 5.7 | Implement | static-drop user file + mode-2 IC for φ ($A_0$ = 0.02); ψ(0) from the map; events at a fixed interval (≈ T/10 = 1.0) | diagnostics: drop axis lengths or the $M_2$ moment vs t | — | dev time | 5.2 |
| 5.8 | Period and damping | 20×20, 80×80×1 el, N = 7, ρ = 1, μ = 0.01, σ = 1, ε = γ = 0.1, $\Gamma=\gamma u_{\max}(t)$, t = 25 | period vs 10.26, decay rate vs 5.6; mass, worst | period error < 5.5 % (the past φ-normal CSF value, context only); decay within 20 % | pilot measures it | 5.6, 5.7 |
| 5.9 | Figure | kthviz: axis-length history vs Lamb; drop at the extremes | notebook | — | 0 | 5.8 |

### Survey facts
Starting point: `../neko-multiphase-spurious/examples/spurious_currents_multiphase/` (branch `eriksie/multiphase/spurious-currents`; `src/`, `EXPERIMENTS.md`, `FINDINGS.md` untracked, results 2026-04-03..06).

### Facts
- **Neko develop has no surface tension or curvature** in `src/`. Default `pnpn` uses constant ρ, μ (`bcknd/cpu/pnpn_res_cpu.f90:67-68`). `full_stress_formulation` takes pointwise μ but advection/BDF still use `rho%x(1,1,1,1)` (`fluid_pnpn.f90:976-1004`): no true variable density.
- Past cases: matched ρ, μ; CSF $\sigma\kappa\nabla\phi$ as a user source term; $\kappa=-\nabla\cdot\hat{\mathbf n}$, $\hat{\mathbf n}=\nabla\phi/|\nabla\phi|$, gather-scatter averaging before and after; $\Gamma=\gamma\,u_{\max}(t)$, $u_{\max}$ measured each step (`spurious_currents.f90:115, 298`).
- Past static drop (Mirjalili–Khanwale–Mani 2023): 1×1, 40×40×1 el, N=7, D=0.4, ρ=300, μ=0.1, σ=1, ε=γ=0.01, La=12000, $t^*$=250. CSF: $Ca_\infty=u_{\max}\mu/\sigma$ = 2.12e-8, $\kappa_{rms}$ 5.022 (exact 5.0), Δp 5.04 (exact 5.0) (`FINDINGS.md`).
- Past oscillating drop: 20×20, 80×80×1, $R_0$=2, mode 2, $A_0$=0.02, ρ=1, μ=0.01, σ=1, ε=γ=0.1, $t_{end}$=25. CSF period 10.82 vs Lamb 10.26 (5.5 %).
- Cost: past runs "~hours" on 16 MPI ranks, egidius CPU. No GPU timing.
- Known risk ("CDI self-starvation", spurious `EXPERIMENTS.md`): with $\Gamma=\gamma u_{\max}(t)$ a quiet flow switches CDI off. Static drop: $u_{\max}\sim10^{-8}$ ⇒ Γ ≈ 0.
- Past κ problem (Couette, item 6): φ normals kink at element faces, $\kappa_{rms}$ 17–20× the physical value. ψ normals are meant to remove this (`../neko-multiphase/NEXT_SESSION.md:627`: "the real downstream prize").

## Item 7 — Continuous relaxation of ψ toward φ (Satheeshchandran-style)
**Split off item 2; todos proposed, not yet agreed.** Idea: replace periodic events by a source in ψ's transport,
$$\partial_t\psi+\mathbf u\cdot\nabla\psi=-\kappa\,(\psi-\psi_\phi)\,\delta_\epsilon(\psi_\phi)+S_{vv}(\psi),$$
the gradient flow of $E$ (their Eq. 24, $\kappa^*=1$ on the advective time scale, p9). Their ψ is never transported (rebuilt by the map every RK stage); they re-initialize only the biconcave capsule (p14). Open: κ scaling, whether far-field ψ still needs events, interplay with item 3's map. Depends on 2.2 ($D_E$ logging) and 3.2 (clipped map).

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 7.1 | κ scaling and support | desk: $\kappa=\kappa^* u_{\max}/L$ (advective scale, their p9) or $\kappa^*/\Delta t$; $\epsilon_\delta$ as in 2.1; explicit or implicit (stiffness: $\kappa\Delta t\le1$) | spec | — | 0 | 2.1 |
| 7.2 | Implement | code: source in ψ's user source term, next to `svv_psi`; uses the clipped map (3.2) | unit test: relaxation of a shifted circle at rate κ | — | dev time | 3.2, 7.1 |
| 7.3 | Can continuous relaxation replace events on RK? | `rk_h32_g0p5.case`, `reinitialize = false`, κ* ∈ {1, 10} | $E_r,E_s,|E_v|$ at T=8, worst; $D_E(t)$ (2.2); band $|\nabla\psi|$ | κ* = 1 keeps $D_E$ below the interval-0.5 pre-event level; the far field still degrades (only the band is relaxed), so outer-band normals may need events | 2 × ~180 s GPU | 7.2, 2.2 |
| 7.4 | Figure / verdict | vs the best of items 1–3 | notebook | — | 0 | 7.3 |

## Item 6 — Couette flow with surface tension
**Decided.** Setup: Soligo, Roccon & Soldati, JCP 376 (2019), as in `../neko-multiphase-couette/examples/cdi_normals_2d_couette/RESULTS.md` (branch `eriksie/multiphase/cdi-normals-2d`).

### Facts (`RESULTS.md`)
- [0,6]×[−1,1]×[0,1/9], x and z periodic, walls u = ±1 at y = ±1; 54×18×1 el, N = 7, Δx = 1/9; R = 0.4 at (3, 0); Re = 0.1 (μ = 10), ρ = 1 matched; ε = 0.05; σ = 4/Ca, Ca ∈ {0.0625, 0.125, 0.1875, 0.25}; t = 20; γ = 0.01 with ST (Γ = γ·1).
- Past φ-normal results (context only): CSF blew up at γ = 0.005 (t = 2.66); at γ = 0.01 it survived with $\kappa_{rms}$ 47.7 vs 2.5. Face kink angle $\delta_{face}$ 8.7–54.7° at σ = 0 depending on γ. D was never measured.
- Target there: $D_{TSH}=\tfrac{35}{32}Ca\,[1+5.6996\cdot\tfrac{3.5}{2}(d/4h)^3]$ (0.0777 at Ca = 0.0625). It is a **3D** small-deformation result; the case is a quasi-2D cylinder. 6.1 must settle the right target.

### Todos

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 6.1 | Right deformation target for a 2D drop in Couette flow; Soligo's own numbers | desk: Soligo et al. (2019) setup (2D or 3D?), a 2D small-deformation theory, or Soligo's D | target D(Ca) with source | TSH (3D) is not the 2D target | 0 | — |
| 6.2 | Implement | static-drop user file + walls u = ±1, periodic x/z, exact Couette IC; events at a fixed interval 0.5 (until item 2's trigger) | D(t) = (L−B)/(L+B), $\kappa_{rms}$, $\delta_{face}$, mass, worst | — | dev time | 5.2 |
| 6.3 | Does ψ-curvature survive and remove the face kink? | Ca = 0.0625, γ = 0.01, ε = 0.05 | survival to t = 20; $\kappa_{rms}$ vs 1/R = 2.5; $\delta_{face}$; steady D vs 6.1 | survives; $\kappa_{rms}$ within 2× of 2.5; $\delta_{face}$ < 5°; D within 10 % | pilot measures it | 6.1, 6.2 |
| 6.4 | D vs Ca | Ca ∈ {0.125, 0.1875, 0.25} | as 6.3 | linear in Ca up to 0.1875, within 10 % of 6.1 | 3 × 6.3 | 6.3 |
| 6.5 | Figure | kthviz: D vs Ca with the target; drop shapes at steady state; κ along the interface | notebook | — | 0 | 6.4 |

**Depends on:** item 5 (5.2 user file, CSF, κ from ψ); items 1–2 (event settings) for the event interval.

## Item 8 — Absolute lengths in the re-initialization: sign width and seed scale
**Open; to be investigated again. Not a change of the method yet.** An event uses two fixed lengths: `redistancing.sign_width` $w_s$ = 0.25 and `redistancing.seed_scale` $r_f$ = 0.1. Neither follows ε, H or the domain size, so the same `.case` values mean something else on another box. That is unsatisfactory, but the alternative that was tried, $w_s=\varepsilon$, did worse.

### What is known
- **Saini et al. use them.** The paper prints $\epsilon=\xi H$ in the sign function (Eq. 46, p9); the code uses 0.25. The author confirmed it as intentional and recommended: an H-free sign function gives a re-distancing distance that does not depend on the mesh (`METHOD.md` § sign width). $r_f$ = 0.1 is the paper's (Eq. 47, p9).
- **The author's code divides ψ by the smallest domain extent L first**, so his width is $0.25L$. Ours has no L. On the unit boxes (L = 1) they agree. Couette (item 6) is [0,6]×[−1,1], where L = 2 by his rule.
- **Tying the width to ε caused problems** (old branch, `git show e5275e4898d:REDISTANCING.md`):
  - at $\Delta\tau=H/(N+1)$ it is a pseudo-CFL of 2.75 on the slab, and 40 events destroyed the run;
  - the old coupled path (width ε, extent 2.5H) gave $E_r(8)$ = 0.835 on Rider–Kothe and diverged on Zalesak at N = 3 and 7. That path also differed in the SVV form, the integrator, dealiasing and the guard, so this does not isolate the width.
- **The width cannot change alone.** It sets the characteristic speed ($|\operatorname{sgn}\psi|\le0.1$ from the seed at $w_s$ = 0.25), and so the stable Δτ and the extent. At $w_s$ = 0.25 with the printed 2.5H the normal was 37° off by t = 0.5 (old branch, `examples/rider_kothe/README.md`).

### Todos

| # | question | case / config | measured (metric, file) | prediction | cost | depends on |
|---|---|---|---|---|---|---|
| 8.1 | Which values do the oscillating drop and Couette use? | desk: $w_s=0.25L$ and $r_f=0.1L$ with L the smallest in-plane extent (his rule for $w_s$; extending it to $r_f$ is our guess), checked against ε, H and R of each case | a table per case: $w_s$, $r_f$, seed speed, wave distance against $9.21\varepsilon$ | — | 0 | before 5.7, 6.2 |
| 8.2 | Was the failure at width ε the time step or the width? | `rk_h32_g0p5.case`, $w_s=\varepsilon$, extent 2.5H, at $\Delta\tau=H/(N+1)$ (= todo 1.3) and at a Δτ with pseudo-CFL ≤ 0.5 | $E_r,E_s,\lvert E_v\rvert$ at T = 8, worst, band $\lvert\nabla\psi\rvert$ and normal per event | the small Δτ is stable; whether its shape error matches 0.25/25H is open | ~2 × 200 s GPU | 1.3 |
| 8.3 | How sensitive are the results to the two lengths? | same case at 25H: $w_s$ ∈ {0.125, 0.5}, $r_f$ ∈ {0.05, 0.2}, one at a time | as 8.2 | $w_s$ matters through the wave distance; $r_f$ through the seed speed | ~4 × 200 s GPU | — |
| 8.4 | A length rule that carries over | desk, from 8.1–8.3: a rule in L, H or ε, and whether the code should apply L itself | a proposal for the user | — | 0 | 8.2, 8.3 |
