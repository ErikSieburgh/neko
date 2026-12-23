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
#   - Modules: GPU/buildenv-gcc/2025b-eb (GCC 14.3, Open MPI 5.0.8, BLAS/LAPACK) and CUDA/12.9.1, the pair Neko and
#     JSON-Fortran are built with here. Set ARRHENIUS_NEKO_MODULES to load others.
#
# The Neko build is at $NEKO_PSI_CDI_CUDA_PREFIX and JSON-Fortran at $JSON_INSTALL; either can be set before sourcing.
[ -n "${WORK:-}" ] || echo "arrhenius-cuda.sh: WORK is not set; the default prefixes need it" >&2
if [ "$(uname -m)" != "aarch64" ]; then
  echo "arrhenius-cuda.sh: $(uname -m) is not a GPU node (aarch64); build and run on one" >&2
fi
ARRHENIUS_NEKO_MODULES="${ARRHENIUS_NEKO_MODULES:-GPU/buildenv-gcc/2025b-eb CUDA/12.9.1}"
module purge > /dev/null 2>&1 || true
for m in $ARRHENIUS_NEKO_MODULES; do
  module load "$m" > /dev/null 2>&1 || echo "arrhenius-cuda.sh: module load $m failed" >&2
done
export LD_PRELOAD="/usr/lib64/libcuda.so.1:/usr/lib64/libnvidia-ml.so.1"
export JSON_INSTALL="${JSON_INSTALL:-$WORK/apps/jsonfortran-9.2.1-gcc14-aarch64}"
export NEKO_PSI_CDI_CUDA_PREFIX="${NEKO_PSI_CDI_CUDA_PREFIX:-$WORK/apps/neko-psi-cdi-cuda}"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:+$LD_LIBRARY_PATH:}${JSON_INSTALL}/lib/"
export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:+$PKG_CONFIG_PATH:}${JSON_INSTALL}/lib/pkgconfig"
export FC="gfortran" CC="gcc" CXX="g++"
export PATH="$NEKO_PSI_CDI_CUDA_PREFIX/bin:$PATH"
echo "psi-CDI CUDA environment, Arrhenius (modules: $ARRHENIUS_NEKO_MODULES, prefix: $NEKO_PSI_CDI_CUDA_PREFIX)"
