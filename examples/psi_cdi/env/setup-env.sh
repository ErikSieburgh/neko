#!/bin/bash
# CPU environment for the psi-CDI cases on this workstation. Usage: source env/setup-env.sh
# The Neko build at $NEKO_PSI_CDI_PREFIX is yours to configure and install (README.md, "Building Neko").
export JSON_INSTALL="/lscratch/sieburgh/local/jsonfortran-gnu-9.2.1"
export NEKO_PSI_CDI_PREFIX="/lscratch/sieburgh/local/neko-psi-cdi"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:+$LD_LIBRARY_PATH:}${JSON_INSTALL}/lib/"
export PKG_CONFIG_PATH="${PKG_CONFIG_PATH:+$PKG_CONFIG_PATH:}${JSON_INSTALL}/lib/pkgconfig"
export FC="gfortran" CC="gcc" CXX="g++"
export PATH="$NEKO_PSI_CDI_PREFIX/bin:$PATH"
echo "psi-CDI CPU environment (prefix: $NEKO_PSI_CDI_PREFIX)"
