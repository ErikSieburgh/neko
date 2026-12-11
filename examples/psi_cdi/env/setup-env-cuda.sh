#!/bin/bash
# CUDA environment for the psi-CDI cases on this workstation. Usage: source env/setup-env-cuda.sh
# The CUDA CFL kernel takes lx <= 10 (polynomial_order <= 9; Neko src/math/bcknd/device/cuda/opr_cfl.cu), so
# advecting_slab_1d (N = 10) runs on the CPU build.
export JSON_INSTALL="/lscratch/sieburgh/local/jsonfortran-gnu-9.2.1"
export NEKO_PSI_CDI_CUDA_PREFIX="/lscratch/sieburgh/local/neko-psi-cdi-cuda"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:+$LD_LIBRARY_PATH:}${JSON_INSTALL}/lib/"
export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:+$PKG_CONFIG_PATH:}${JSON_INSTALL}/lib/pkgconfig"
export FC="gfortran" CC="gcc" CXX="g++"
export PATH="$NEKO_PSI_CDI_CUDA_PREFIX/bin:$PATH"
echo "psi-CDI CUDA environment (prefix: $NEKO_PSI_CDI_CUDA_PREFIX)"
