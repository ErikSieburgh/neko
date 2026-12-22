# TODOs

The ordered checklist for [`ANALYSIS_PLAN.md`](ANALYSIS_PLAN.md). Each line names the todo's number in the plan, where its question, configuration, metric, prediction and cost are. Tick a todo when its prediction stands next to the measured value and the result is in the case README.

Legend: **desk** = no run; **code** = a code change; **run** = GPU time (RTX 3090 equivalent, from the gate timers).

## Phase 1: the (ξ, γ/u_max) sweep (item 0)

- [x] 0.1 **code**: rebase `eriksie/psi-transport/sweep` onto main; fix the base-case paths; score through main's `post/`.
- [x] 0.2 **code**: write the old branch's pilots (N = 5, 6, 7) into `sweep/README.md`, marked as old code with the exact ψ(0).
- [ ] The user clones the sweep branch on Arrhenius, at `eriksie/psi-transport/sweep-fold-test` or later: `edge`, `--H` and `hcheck` are only there. The edge ladders and steps 1–3 (0.35, 0.4, 0.6, 0.7) run on Arrhenius; a run on egidius needs the user's OK.
- [ ] 0.3 **run**, optional: two gate cells on Arrhenius, inside `logs/gate/envelope/BANDS.md` (~15 min).
- [x] 0.25 **code**: the ε axis is ξ = Nε/H, shared by every N; `heatmap.py edge`; `arrhenius.slurm`, 4 cells per task (`sweep/README.md` § Why ξ).
- [x] 0.26 **code**: `gen_sweep.py --H` and `hcheck`; the three overshoot edges on `heatmap.py edge`; the rule under test and the H check's criterion (`sweep/README.md`).
- [x] 0.27 **code**: `gen_sweep.py edge`; the 1D edges at seven γ and their fit; $E_{sharp}$; the main figure, `heatmap.py collapse`.
- [ ] 0.35 **run**, Arrhenius: `arrhenius.slurm --array=0` alone on the N = 3 edge root, to test the script; then the edge ladders at N = 3, 5, 7, 70 cells each, `--array=0-17` (≈ 1.6 GPU-h), laid out to bracket the 1e-6 and the 1e-12 edge. Before the full grids: they are cheap and show the curve first.
- [ ] 0.36 **desk**: `heatmap.py collapse` on the edge ladders: do the 2D 1e-6 edges, the main curve, follow the 1D curve at every γ/u_max? The 1e-12 edges next to them.
- [ ] 0.37 **desk**: where in the domain, and when, does Zalesak's worst value occur? From the ladders' end frames (`logs/fold/Z*`) and `bnd` lines if possible. The slot corners as the cause of its floor are a hypothesis.
- [ ] 0.4 **run**, Arrhenius, step 1: the full grids at N = 3 and N = 5, 112 cells each (≈ 2 + 16 GPU-h).
- [ ] 0.5 **desk**: heatmaps, results into the Zalesak and drop READMEs.
- [ ] 0.6 **run**, Arrhenius, step 2: the H check, N = 5 at H = 1/25 and 1/100 (≈ 9 GPU-h), against the criterion in `sweep/README.md` § The H check: each overshoot edge within ×1.2 of H = 1/50's; $E_s$ and $E_r$ reported next to them.
- [ ] 0.7 **run**, Arrhenius, step 3, only if 0.6 passes: the full grid at N = 7 (≈ 68 GPU-h). If it does not, stop and ask the user.
- [ ] **desk**, the user with collaborators: is an overshoot between 1e-6 and 1e-3 acceptable?
- [ ] 0.8 **desk**: the edge map of N = 3, 5, 7 (`heatmap.py edge`) against the prediction, mass, z-variation.
- [ ] 0.9 **run**, optional: a full-length ξ ladder on Rider–Kothe at H = 1/32 (~40 min, estimate): does the rule hold under strain?

## Phase 2: surface tension (items 5, 6)

While the sweep runs:
- [ ] 5.1 **desk**: the static drop's paper, its resolutions and Ca values; how Δx maps to H/N; dt.
- [ ] 5.6 **desk**: the Lamb period and viscous decay for the 2D mode-2 drop.
- [ ] 6.1 **desk**: the right deformation target for a 2D drop in Couette flow.

Then:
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

## Phase 3: the ψ machinery (items 1–4, 7)

Desk, no dependency:
- [ ] 1.1 **desk**: wave distance per extent at sign width 0.25.
- [ ] 3.1 **desk**: map seed against the current seed (speed, floor).
- [ ] 4.1 **desk**: γ and β definitions.
- [ ] 2.1 **desk**: fix $D_E$ (Eq. 19 mapped) and $\epsilon_\delta$.

No code needed:
- [ ] 4.2 **run**: RK H = 1/32 at γ = 0.196, 0.25, 1 (~10 min).
- [ ] 4.3 **run**: RK H = 1/128 at γ = 0.125 (~2.4 h).
- [ ] 4.4 **desk**: convergence along constant γ against constant β.
- [ ] 4.5 **desk**: figure and answer note.

After the RK blow-up diagnosis (`logs/rk_blowup/`):
- [ ] 1.2 **run**: RK H = 1/32, extent 12.5, 5, 2.5 (~10 min).
- [ ] 1.3 **run**: the paper's pair, extent 2.5 with sign width ε (~3 min).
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
