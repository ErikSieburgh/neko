# psi-CDI cases

Neko's Conservative Diffuse Interface (CDI) method for a phase field $\phi$, with the compression term's interface
normal taken from a separately transported signed distance $\psi$, not from $\phi$'s own gradient.
- **The $\psi$ machinery** (SVV transport; re-initialization by a reseed and the re-distancing equation) takes its
  equation forms and parameters from Saini & Tomboulides (JCP 2026). The transported-distance normal predates them
  (Al-Salami et al., JCP 2021), and their re-distancing equation is the classical one (Sussman et al., JCP 1994).
- **The $\phi$ equation is Neko's CDI**, the one intended difference from their split conservative level set.
- **Why CDI needs a $\psi$ normal** on a spectral element method is the sibling repo's investigation,
  `../neko-multiphase/` (`CDI_IN_SEM.md`).

The method, its sources and its verification: [`METHOD.md`](METHOD.md). What is open:
[`NEXT_SESSION.md`](NEXT_SESSION.md).

## The cases

| case | Saini | what it shows | $\psi$ maintained |
|---|---|---|---|
| [`redistance_circles`](redistance_circles/README.md) | §4.4 | the re-distancing equation alone, against his Table 2 | it is the whole case |
| [`advecting_slab_1d`](advecting_slab_1d/README.md) | §4.2's mesh | 1D: the $\psi$ normal under uniform advection, twenty flow-throughs | no |
| [`zalesak_disk`](zalesak_disk/README.md) | §4.3 | rigid rotation of a slotted disk, one turn | no |
| [`advecting_drop`](advecting_drop/README.md) | none | a drop carried along the diagonal, one return | no |
| [`rider_kothe`](rider_kothe/README.md) | §4.5 | the only case with strain; his re-initialization every 0.5 | yes |

- Every number is in the case READMEs, with its source.
- The slab, Zalesak and the drop are isometries: they cannot show whether $\psi$ needs maintaining. Rider–Kothe can.

## Layout

| path | holds |
|---|---|
| `common/psi_cdi.f90` | module `psi_cdi`: every shared routine (settings, SVV, the normal, the CDI terms, re-distancing, re-initialization, diagnostics) |
| `common/manifest.sh` | `write_manifest`: each output directory gets a `MANIFEST` (branch commit; the Neko version, prefix, `libneko` hash and configuration; binary and file hashes; device, host) |
| `<case>/<case>.f90` | the case's user file: geometry, velocity, exact solution and the Neko hooks |
| `<case>/*.case` | the shipped cases; every method value is a required `case.cdi` key (`METHOD.md` §6) |
| `<case>/run.sh` | builds the mesh and the binary if needed, runs the cases, writes the manifests |
| `tests/` | unit tests (`psi_cdi_tests.f90`), the verification cases, `run_tests.sh`, `test_norms.py` (the contour scorer), and `check_docs.py` |
| `post/` | the metrics (`norms.py`), exact solutions (`exact.py`), readers (`io.py`); scores only outputs with a `MANIFEST` |
| `<case>/visualize.ipynb`, `<case>/evidence/` | one short notebook per case and its figures; the case README says which runs each figure is from, `evidence/SOURCES.md` which were copied from the old branch |
| `env/` | `setup-env.sh` (CPU) and `setup-env-cuda.sh` (GPU) |
| `logs/`, `<case>/logs/` | gitignored, local: run outputs and the gate records (`logs/gate/STATUS.md`) |

## Building Neko

This branch sits on Neko develop. The build is yours to configure and install. The prefixes are set in `env/`;
edit `JSON_INSTALL` and the prefix there for another machine.

CPU (in-tree):

```bash
source examples/psi_cdi/env/setup-env.sh
./regen.sh
./configure --prefix=$NEKO_PSI_CDI_PREFIX FC=mpif90
make -j install
```

GPU (CUDA, out-of-tree; `sm_86` is an RTX 3090, check yours with
`nvidia-smi --query-gpu=compute_cap --format=csv,noheader`):

```bash
source examples/psi_cdi/env/setup-env-cuda.sh
mkdir -p build-cuda && cd build-cuda
../configure --prefix=$NEKO_PSI_CDI_CUDA_PREFIX FC=mpif90 --with-cuda=/usr CUDA_ARCH=-arch=sm_86
make -j install
```

- **Switching** between an in-tree and an out-of-tree build needs `make distclean` first.
- **Which `neko` runs** is decided by the `setup-env*.sh` you sourced.
- **`advecting_slab_1d` is CPU-only:** Neko's CUDA CFL kernel (`opr_cfl.cu`) takes lx ≤ 10, so `polynomial_order` ≤ 9<!-- src: env/setup-env-cuda.sh#line:polynomial_order -->;
  the slab runs $N=10$.

## Running a case

```bash
source examples/psi_cdi/env/setup-env-cuda.sh    # or setup-env.sh; once per shell
cd examples/psi_cdi/<case>
./run.sh                                         # every .case here; or ./run.sh <name> for one
```

- `run.sh` makes the mesh (`genmeshbox`) if it is missing, and the binary
  (`makeneko ../common/psi_cdi.f90 <case>.f90`) if it is missing or older than the sources.
- Outputs go to `logs/output_<name>/` with a `MANIFEST`, and the run log to `logs/<name>.log`.
- `run.sh` runs one rank. Run logs are large: grep them for the tags `bnd`, `|grad psi|`, `reinit event`.
- **Several runs at once:** Open MPI binds every one-rank `mpirun` to core 0, so concurrent runs share one core (a
  slab took 8759 s <!-- src: logs/gate/STATUS.md#line:537 s vs 8759 s --> that way, against 537 s
  <!-- src: logs/gate/STATUS.md#line:537 s vs 8759 s --> unbound). With Open MPI 5, run
  `export PRTE_MCA_hwloc_default_binding_policy=none` first (checked with `mpirun --report-bindings`,
  `logs/docs/WALKTHROUGH.md`).
- `makeneko` fails with "Text file busy" while a running `neko` holds the binary.

## Checking

```bash
cd examples/psi_cdi/tests
./run_tests.sh                 # unit tests, the line test and the guards, on a CPU build
./run_tests.sh slab            # the slab verification cases (CPU)
python3 test_norms.py          # the contour scorer on exact shapes
python3 check_docs.py --root <checkout holding logs/gate>   # every number in these docs against its source
```

## Scoring a run

`post/` reads an output directory with a `MANIFEST` and computes Saini's $E_r$, $E_s$, $E_v$ and the worst
violation (`METHOD.md` §9). Each case's `visualize.ipynb` does that for its shipped cases (`post/score.py`); for one run by hand:

```bash
cd examples/psi_cdi
/lscratch/sieburgh/local/venv-neko/bin/python - <<'PY'
from post import io, exact, norms
run = io.load_run("advecting_slab_1d/logs/output_slab_e0p10_g1")
t, phi, _ = run.frame(len(run.files) - 1)
print(t, norms.E_r(phi, exact.phase(exact.slab(t)(run.msh.x), 0.01), run))
PY
```

- It needs the `venv-neko` environment (`pysemtools`, `matplotlib`, `mpi4py`); open notebooks through a Jupyter
  server.
- **"buffer overflow detected" on reading a field file** is Open MPI's MPI-IO `lockedfile` component with a long path:
  `export OMPI_MCA_sharedfp=^lockedfile`, or work from a shorter path.
- Score the frame nearest $T$, against the exact solution at that frame's own time (`../../CLAUDE.md`).
