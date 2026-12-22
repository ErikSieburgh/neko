# TODOs

The ordered checklist for [`ANALYSIS_PLAN.md`](ANALYSIS_PLAN.md). Each line names the todo's number in the plan, where its question, configuration, metric, prediction and cost are. Tick a todo when its prediction stands next to the measured value and the result is in the case README.

Legend: **desk** = no run; **code** = a code change; **run** = GPU time (RTX 3090 equivalent, from the gate timers).

## Phase 1: the (ξ, γ/u_max) sweep (item 0)

- [x] 0.1 **code**: rebase `eriksie/psi-transport/sweep` onto main; fix the base-case paths; score through main's `post/`.
- [x] 0.2 **code**: write the old branch's pilots (N = 5, 6, 7) into `sweep/README.md`, marked as old code with the exact ψ(0).
- [x] The sweep branch is on the fork.
- [ ] Clone it on Arrhenius and build there.
- [ ] 0.3 **run**, optional: two gate cells on Arrhenius, inside `logs/gate/envelope/BANDS.md` (~15 min).
- [x] 0.25 **code**: the ε axis is ξ = Nε/H, shared by every N; `heatmap.py edge`; `arrhenius.slurm`, 4 cells per task (`sweep/README.md` § Why ξ).
- [ ] 0.4 **run**: the N = 5 grid, 112 cells (≈ 14 GPU-h); first `arrhenius.slurm --array=0` alone, to test the script.
- [ ] 0.5 **desk**: heatmaps, results into the Zalesak and drop READMEs.
- [ ] 0.6 **run**: N = 6 and 7 on the same ξ grid (≈ 30 + 67 GPU-h); decide from the N = 5 timings whether N = 6 needs only a ξ-diagonal; compare across N by $d_{mean}$.
- [ ] 0.7 **desk**: the edge map of all three N (`heatmap.py edge`) against the prediction, mass, z-variation.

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
