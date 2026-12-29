# TODOs

The ordered checklist for [`ANALYSIS_PLAN.md`](ANALYSIS_PLAN.md). Each line names the todo's number in the plan, where its question, configuration, metric, prediction and cost are. Tick a todo when its prediction stands next to the measured value and the result is in the case README.

Legend: **desk** = no run; **code** = a code change; **run** = GPU time (RTX 3090 equivalent, from the gate timers).

## Phase 1: the (ξ, γ/u_max) sweep (item 0)

- [x] 0.1 **code**: rebase `eriksie/psi-transport/sweep` onto main; fix the base-case paths; score through main's `post/`.
- [x] 0.2 **code**: write the old branch's pilots (N = 5, 6, 7) into `sweep/README.md`, marked as old code with the exact ψ(0).
- [x] The sweep branch is on the fork.
- [x] The sweep branch is cloned and Neko built on Arrhenius. Its first check: the 18 N = 3 ladder cells (12 drop, 6 Zalesak) match egidius, $E_r$ to 3e-8 and $d_{mean}$ to 2e-7 relative.
- The edge ladders and steps 1–3 (0.35, 0.4, 0.6, 0.7) run on Arrhenius; a run on egidius needs the user's OK.
- [ ] 0.3 **run**, optional: two gate cells on Arrhenius, inside `logs/gate/envelope/BANDS.md` (~15 min).
- [x] 0.25 **code**: the ε axis is ξ = Nε/H, shared by every N; `heatmap.py edge`; `arrhenius.slurm`, 4 cells per task (`sweep/README.md` § Why ξ).
- [x] 0.26 **code**: `gen_sweep.py --H` and `hcheck`; the three overshoot edges on `heatmap.py edge`; the rule under test and the H check's criterion (`sweep/README.md`).
- [x] 0.27 **code**: `gen_sweep.py edge`; the 1D edges at seven γ and their fit; $E_{sharp}$; the main figure, `heatmap.py collapse`.
- [x] 0.35 **run**, Arrhenius: `arrhenius.slurm --array=0` alone on the N = 3 edge root, to test the script; then the edge ladders at N = 3, 5, 7, 70 cells each, `--array=0-17` (≈ 1.6 GPU-h), laid out to bracket the 1e-6 and the 1e-12 edge. Before the full grids: they are cheap and show the curve first.
- [ ] 0.36 **desk**: `heatmap.py collapse` on the edge ladders: do the 2D 1e-6 edges, the main curve, follow the 1D curve at every γ/u_max? The 1e-12 edges next to them.
- [x] 0.37 **desk**: where and when Zalesak's worst value occurs: at large ε at the domain edge, not at the slot (`sweep/README.md` § Three checks on egidius, 3).
- [x] 0.4 **run**, Arrhenius, step 1: the full grids at N = 3 and N = 5, 112 cells each (≈ 2 + 16 GPU-h).
- [x] 0.5 **desk**: heatmaps, results into the Zalesak, drop, Rider–Kothe and sweep READMEs.
- [x] 0.6 **run**, Arrhenius, step 2: the H check, N = 5 at H = 1/25 and 1/100 (≈ 9 GPU-h), against the criterion in `sweep/README.md` § The H check: each overshoot edge within ×1.2 of H = 1/50's; $E_s$ and $E_r$ reported next to them. **Result:** all edges in range except Zalesak's 1e-6 at H = 1/25, which comes from the domain edge (`sweep/README.md` § Three checks on egidius, 3).
- [x] 0.7 **run**, Arrhenius, step 3: the full grid at N = 7 (`sweep/README.md` § The grids on Arrhenius).
- [ ] **desk**, the user with collaborators: is an overshoot between 1e-6 and 1e-3 acceptable?
- [ ] 0.8 **desk**: the edge map of N = 3, 5, 7 (`heatmap.py edge`) against the prediction, mass, z-variation.
- [x] 0.9 **run**, egidius: a full-length ξ ladder on Rider–Kothe at H = 1/64, N = 5: the 1e-6 edge is about 1.5 times the 1D curve's (`sweep/README.md` § Three checks on egidius).
- [x] 0.91 **run**, egidius: the drop at H = 1/25 and 1/100, full length: the 1e-6 edge does not move.
- [x] 0.92 **run**, egidius: why the drop at H = 1/100, γ/u_max 1, ξ 0.5535 blows up at t = 0.87: compression on normals made from noise, where ψ is flat (`sweep/README.md` § Three checks on egidius).
- [ ] 0.94 **code**, the user decides: fade the compression out where ψ is flat, factor $(22^2-(\psi/\varepsilon)^2)/(22^2-20^2)$ clipped to [0, 1], in `compression_rhs`. Tested on three drop runs only. Before adopting: the unit tests, the gate runs, Rider–Kothe (its events give ψ another floor), and why φ in the flat region rose from 1.6e-11 to 6e-10 in the good run (H = 1/50, γ/u_max 1, ξ 0.797).
- [x] 0.93 **run**, Arrhenius: Rider–Kothe at N = 3 and 7, 12 cells each, and 4 cells at N = 5 as a check of the machine: does its edge fold on ξ too? (`sweep/README.md` § Rider–Kothe at other N.) **Result:** the machine check passed (E_r, E_s within 0.04 %). The edge does not fold: at γ/u_max 1 the 1e-6 edge is ξ 1.13, 1.32, 1.66 at N = 3, 5, 7, and no prediction holds within ×1.25 everywhere. In `sweep/README.md` § Rider–Kothe at other N.
- [x] 0.95 **desk**: the Arrhenius edges of 0.35, 0.4 and 0.7 are in `sweep/README.md` § The grids on Arrhenius.
- [x] 0.96 **desk**: Zalesak at H = 1/100: why is the overshoot of the first steps larger than at H = 1/50? **Result:** the slot-top corners of the start shape, in φ and ψ. A start rounded over H/2 removes it. In `zalesak_disk/README.md` § The start-up overshoot.
- [x] 0.97 **desk**: Zalesak at N = 7, γ/u_max 1 and 2: the start transient at t = 0.018 that sets the 1e-6 edge. Same cause as 0.96? **Result:** a related cause, a kink in ψ on the slot's centre line. With a rounded start, N = 5 stays below 1e-11 over a full turn at ξ 0.91 and 1.00 (γ/u_max 1 and 2), so those sharp-start edges are start-up artefacts. At γ/u_max 1/8, peaks after each quarter turn still set the edge. In `zalesak_disk/README.md` § The start-up overshoot.

## Phase 2: surface tension (items 5, 6)

While the sweep runs:
- [ ] 5.1 **desk**: the static drop's paper, its resolutions and Ca values; how Δx maps to H/N; dt.
- [ ] 5.6 **desk**: the Lamb period and viscous decay for the 2D mode-2 drop.
- [ ] 6.1 **desk**: the right deformation target for a 2D drop in Couette flow.

Then:
- [ ] 8.1 **desk**, before 5.7 and 6.2: the sign width and seed scale on a box that is not the unit square (item 8).
- [ ] 5.2 **code**: `static_drop/` case; κ from ∇ψ/|∇ψ|; CSF user source term; κ unit test.
- [ ] 5.3 **run**: static-drop pilot, 40×40×1, N = 7: Ca at t* = 250 and wall time.
- [ ] 5.4 **run**: Ca convergence, 10–80 elements per direction.
- [ ] 5.5 **desk**: figure.
- [ ] 5.7 **code**: oscillating-drop case, with events.
- [ ] 5.8 **run**: period and damping against Lamb.
- [ ] 5.9 **desk**: figure.
- [ ] 6.2 **code**: Couette case.
- [ ] 6.3 **run**: Ca = 0.0625: survival, κ_rms, face kink, D.
- [ ] 6.4 **run**: Ca = 0.125, 0.1875, 0.25.
- [ ] 6.5 **desk**: figure.

## Phase 3: the ψ machinery (items 1–3, 7, 8)

Desk, no dependency:
- [ ] 1.1 **desk**: wave distance per extent at sign width 0.25.
- [ ] 3.1 **desk**: map seed against the current seed (speed, floor).
- [ ] 2.1 **desk**: fix $D_E$ (Eq. 19 mapped) and $\epsilon_\delta$.

Extent, sign width and seed (the RK blow-up diagnosis they waited for is done):
- [ ] 1.2 **run**: RK H = 1/32, extent 12.5, 5, 2.5 (~10 min).
- [ ] 1.3 **run**: the paper's pair, extent 2.5 with sign width ε (~3 min).
- [ ] 8.2 **run**, with 1.3: sign width ε at a stable Δτ, to separate the width from the time step (~7 min).
- [ ] 8.3 **run**: sensitivity to the sign width and the seed scale (~13 min).
- [ ] 8.4 **desk**: a rule for the two absolute lengths that carries over between boxes; the user decides.
- [ ] 1.4 **run**: the best short extent at H = 1/64 (~19 min).
- [ ] 1.5 **desk**: the computational gain.
- [ ] 1.6 **desk**: figure.
- [ ] 3.2 **code**: clipped map seed for events (experimental).
- [ ] 3.3 **run**: RK H = 1/32 with the map seed (~3 min).
- [ ] 3.4 **run**: H = 1/64, only if 3.3 differs by more than 10 %.
- [ ] 3.5 **desk**: figure.

Trigger, then continuous relaxation:
- [ ] 2.2 **code**: log $D_E$, with a unit test.
- [ ] 2.3 **run**: RK H = 1/32, reinit interval 0.5, 1 and 2 (~10 min).
- [ ] 2.4 **desk**: the threshold $D_{th}/H$.
- [ ] 2.5 **code + run**: threshold trigger at 2–3 values (~10 min).
- [ ] 2.6 **run**: H = 1/64 (~20 min).
- [ ] 2.7 **desk**: figure.
- [ ] 7.1–7.4: continuous relaxation of ψ toward φ (proposed, scope to agree).
