#!/bin/bash
# CUDA environment for the psi-CDI cases on Arrhenius (NAISS), GPU nodes. Usage: source env/arrhenius-cuda.sh
#
# UNTESTED: written from the machine notes (Rostam/ARRHENIUS.md), never sourced on Arrhenius. Check the module,
# the prefixes and one small case before a sweep.
#
# Machine facts (Rostam/ARRHENIUS.md):
#   - GPU nodes are aarch64 (4x GH200 per node, GPU i on socket i); the login node is x86_64 and has its own L40,
#     so nvidia-smi working is no proof of a GPU node. Build and run on a GPU node.
#   - Slurm accounts need the suffix: naiss2026-1-32-gpu (GPU), naiss2026-1-32-cpu (CPU).
#   - The EasyBuild RPATH points at the CUDA driver stub (cudaErrorStubLibrary); every run preloads the real
#     driver, below.
#   - Never pipe `module load`: it is a shell function, and a pipe drops the environment.
#   - Launcher: `srun --mpi=pmix` works everywhere; plain srun starts singletons (site default PMI2).
#   - Storage: $WORK (/nobackup/proj/disk/complex_flow/personal/sieburgh), $FLASH for scratch run directories.
#   - Modules: GPU/buildenv-gcccuda/2026.03-cu13.0 (gcc + CUDA 13) is listed for builds without HYPRE, which
#     Neko's psi-CDI cases are; GPU/buildenv-nvhpc/25.9-cu12.9.1-eb (CUDA 12.9) is the recipe that builds HYPRE.
#     Set ARRHENIUS_NEKO_MODULE to pick the other.
#
# The Neko build at $NEKO_PSI_CDI_CUDA_PREFIX and JSON-Fortran at $JSON_INSTALL are yours to install; both
# defaults below are placeholders under $WORK/apps, and either can be set before sourcing.
[ -n "${WORK:-}" ] || echo "arrhenius-cuda.sh: WORK is not set; the default prefixes need it" >&2
if [ "$(uname -m)" != "aarch64" ]; then
  echo "arrhenius-cuda.sh: $(uname -m) is not a GPU node (aarch64); build and run on one" >&2
fi
ARRHENIUS_NEKO_MODULE="${ARRHENIUS_NEKO_MODULE:-GPU/buildenv-gcccuda/2026.03-cu13.0}"
module load "$ARRHENIUS_NEKO_MODULE" > /dev/null 2>&1 \
  || echo "arrhenius-cuda.sh: module load $ARRHENIUS_NEKO_MODULE failed" >&2
export LD_PRELOAD="/usr/lib64/libcuda.so.1:/usr/lib64/libnvidia-ml.so.1"
export JSON_INSTALL="${JSON_INSTALL:-$WORK/apps/jsonfortran-gnu}"
export NEKO_PSI_CDI_CUDA_PREFIX="${NEKO_PSI_CDI_CUDA_PREFIX:-$WORK/apps/neko-psi-cdi-cuda}"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:+$LD_LIBRARY_PATH:}${JSON_INSTALL}/lib/"
export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:+$PKG_CONFIG_PATH:}${JSON_INSTALL}/lib/pkgconfig"
export FC="gfortran" CC="gcc" CXX="g++"
export PATH="$NEKO_PSI_CDI_CUDA_PREFIX/bin:$PATH"
echo "psi-CDI CUDA environment, Arrhenius (module: $ARRHENIUS_NEKO_MODULE, prefix: $NEKO_PSI_CDI_CUDA_PREFIX)"
