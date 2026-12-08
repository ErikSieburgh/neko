# The (ε/H, γ/u_max) sweep

One map per polynomial order N of how the CDI parameters set boundedness and shape error. Two cases: Zalesak's
disk (`../zalesak_disk`) and the diagonal drop (`../advecting_drop`). Every cell is one Neko run.

## Files

| file | what it does |
|---|---|
| `gen_sweep.py pilot\|full <root> --N n [--c0 c]` | writes `<root>/{zalesak,drop}/<tag>/<tag>.case` and `<root>/manifest.csv` (pilot: 18 cells; full: 112) |
| `run_sweep.sh build <root>` | writes `<root>/box.nmsh` with genmeshbox, makeneko each case from `common/psi_cdi.f90` and its `.f90`, links `./neko` into every cell, writes `<root>/dirlist.txt` |
| `run_sweep.sh cell <root> <k>` / `all <root>` | runs manifest row k (or every row) with `mpirun --bind-to none -np 1`, then writes the cell's `output/MANIFEST` |
| `run_sweep.sh manifest <root>` | writes `output/MANIFEST` in every cell run by another launcher (a job array over `dirlist.txt`) |
| `measure_sweep.py <root> [out.csv]` | E_r, E_s, E_v, worst overshoot, zspread, contour distance d_mean/d_max/d_mean0 → `<root>/results.csv` |
| `measure.slurm <root>` | `measure_sweep.py` as an Arrhenius CPU job (partition fat, `$WORK/apps/venv-neko-post`) |
| `heatmap.py sweep <csv> <tag> [case]` | the maps, next to the csv in `figs/`; `heatmap.py predict [N]` draws the 1D prediction |
| `surrogate1d.py map --N n` | the 1D prediction → `surrogate_map_N<n>.{npz,txt}`; `gen_sweep.py full` places the repeat cells from it |
| `pilots/pilot_N{5,6,7}.csv`, `timing_N*.txt`, `manifest_N*.csv` | the 3×3 pilot cells of both cases, their timings and generator manifests: the reference for a cross-machine check |

`NEKO_REPO` is the repository root the scripts read. Its default is this checkout. No script writes into it.
`measure_sweep.py` scores through `../post/`, which reads only outputs with a `MANIFEST` (`../post/io.py`).

## The grid

| | |
|---|---|
| Zalesak | one rotation, T = 2; u_max = π/√2 at the domain corners (`zalesak_disk.f90`) |
| drop | R = 0.25, u = (1, 1)/√2, one diagonal period, T = √2; u_max = 1 (`advecting_drop.f90`) |
| ε/H | 0.1, 0.1348, 0.1817, 0.2449, 0.3302, 0.4451, 0.6: seven log-spaced (`gen_sweep.py`, `XI_H`); ξ = N ε/H |
| γ/u_max | 1/32, 1/16, 1/8, 1/4, 1/2, 1, 2 (`GAM`) |
| repeats | 7 per case, one per γ column on the first row `surrogate_map_N<N>.npz` predicts bounded, at Δt × 0.99875 (`rep = 1`, tag `_r`) |
| pilot | ε/H ∈ {0.1, 0.2449, 0.6} × γ/u_max ∈ {1/8, 1/2, 2} (`PILOT`) |

Fixed in every cell (`gen_sweep.py`): H = 1/50 on the unit square, 50×50×1 elements; BDF3/EXT3; dealias on;
`reinitialize` false, so ψ at t = 0 is the inverse tanh map of φ and is then transported; `svv_psi` c0 = 0.1 at
N/2; φ's solver tolerance 1e-12; frames at t = 0 and T only; the `bnd` log line every 100 steps
(`LOG_EVERY` in `../common/psi_cdi.f90`). Every other key comes from `zalesak_e0p2449_g0p5.case` and
`drop_e0p2449_g0p5.case`. The N = 5 Zalesak cell at ε/H 0.2449, γ/u_max 1/2 equals the shipped
`zalesak_e0p2449_g0p5.case` except for the mesh path and the output directory.

Δt is the same for every grid cell of one N. It is the N = 5 step count scaled by h_GLL,min(5)/h_GLL,min(N), so the
compression number γ u_max Δt / h_GLL,min at γ/u_max = 2 changes by at most 0.0001 across N, and stays below the 0.05 that
`psi_cdi.f90` enforces (`C_COMP_MAX`):

| N | Zalesak steps / Δt | drop steps / Δt | compression number at γ/u_max = 2 (Zalesak / drop) | pilot s per cell (Zalesak / drop) |
|---|---|---|---|---|
| 5 | 80000 / 2.50e-5 | 28800 / 4.91e-5 | 0.0473 / 0.0418 | 913 / 328 |
| 6 | 110800 / 1.81e-5 | 39900 / 3.54e-5 | 0.0472 / 0.0418 | 1936 / 748 |
| 7 | 146600 / 1.36e-5 | 52800 / 2.68e-5 | 0.0473 / 0.0418 | 4351 / 1492 |

Steps, Δt and compression numbers: `gen_sweep.py` output. Seconds: the mean over each case's completed cells in
`pilots/timing_N*.txt`, host egidius, one cell at a time.

## Measures

`measure_sweep.py` scores the end frame against the exact shape at the frame's own time. Neko's accumulated time
can end one round-off short of T, so it takes one more step and writes the end frame at T + Δt.

- E_r, E_s, E_v: the relative L1, shape and volume errors of Saini & Tomboulides (JCP 2026), Eqs. (79)–(81), as
  `../post/norms.py` computes them (denominator: the exact area).
- E_s counts GLL nodes on either side of a sharp Heaviside, so it is quantised. At N = 6 an element-centre node
  row lies on Zalesak's slot top, y = 0.85 = 42.5 H. d_mean, the mean distance between the computed φ = 0.5 contour and
  the exact boundary in units of H, is not quantised.
- d_mean0 is d_mean of the t = 0 frame: the floor the initial condition sets on this mesh.
- worst is the largest overshoot of φ outside [0, 1] over the `bnd` lines and both frames.

## Cross-machine check against the pilots

`pilots/` holds the pilot cells at N = 5, 6 and 7, measured with the same definitions. On the N = 5 pilot frames,
this `measure_sweep.py` reproduces `pilots/pilot_N5.csv` to 1e-12 relative for three cells (Zalesak ε/H 0.2449,
γ/u_max 1/8; drop ε/H 0.2449, γ/u_max 1/2; the diverged Zalesak ε/H 0.1, γ/u_max 2).

The pilots ran the user files with sha256 prefixes `2490d842135b` (Zalesak) and `7de06c0f99ee` (drop)
(`src_sha` in `pilots/manifest_N*.csv`). Their `.case` files set no `psi_init`, and that user file's default is
`exact`: ψ at t = 0 is the exact distance. Here it is the inverse tanh map of φ.
A difference against the pilots can come from that or from the machine. Compare per cell: E_r, E_s, d_mean;
the boundedness class (≤1e-12, ≤1e-6, ≤1e-3, >1e-3); |E_v|; zspread; seconds.

## Running

Locally, with the Neko environment on PATH (`../env/setup-env-cuda.sh`):

```bash
cd examples/psi_cdi/sweep
python3 gen_sweep.py pilot /scratch/sweep_N5 --N 5
./run_sweep.sh build /scratch/sweep_N5
./run_sweep.sh all /scratch/sweep_N5
python3 measure_sweep.py /scratch/sweep_N5
python3 heatmap.py sweep /scratch/sweep_N5/results.csv sweep_N5 zalesak
```

On Arrhenius (`../env/arrhenius-cuda.sh`): build on a GPU node, because the GPU nodes are aarch64 and the login
node is x86_64 (`Rostam/ARRHENIUS.md`). Run the cells as a job array over `dirlist.txt`, then
`./run_sweep.sh manifest <root>` and `sbatch measure.slurm <root>`. `heatmap.py` needs kthviz
(`../post/style.py`), so draw the maps locally.

Run directories hold every frame. Keep them on scratch storage and copy only `manifest.csv`, `results.csv`,
`timing.txt`, `binaries.txt` and the `output/MANIFEST` files.
