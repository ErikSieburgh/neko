#!/bin/bash
# advecting_slab_1d: build the user file and run its cases. ./run.sh [name ...]   (default: every .case here)
# Source ../env/setup-env-cuda.sh (or setup-env.sh) first. Outputs go to logs/output_<name>, each with a MANIFEST
# (../common/manifest.sh) that ../post/ requires; run logs to logs/<name>.log.
# CPU only: N = 10 is above the CUDA kernels' polynomial_order cap of 9. Source ../env/setup-env.sh.
set -u
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
source ../common/manifest.sh
command -v makeneko > /dev/null || { echo "no makeneko on PATH: source ../env/setup-env-cuda.sh"; exit 1; }
mkdir -p logs
[ -f box.nmsh ] || { genmeshbox 0 1 0 0.1 0 0.1 10 1 1 .true. .true. .true. > logs/genmeshbox_box.log; }
src="../common/psi_cdi.f90 advecting_slab_1d.f90"
if [ ! -x logs/build/neko ] || [ -n "$(find $src -newer logs/build/neko)" ]; then
  mkdir -p logs/build
  (cd logs/build && makeneko $(for f in $src; do echo "$here/$f"; done) > build.log 2>&1) \
    || { echo "build failed: logs/build/build.log"; exit 1; }
fi
names=${*:-$(ls *.case | sed 's/\.case$//')}
for n in $names; do
  rm -rf logs/output_$n
  echo "$n start $(date +%T)"
  mpirun -np 1 logs/build/neko $n.case > logs/$n.log 2>&1; rc=$?
  write_manifest logs/output_$n logs/build/neko $n.case logs/$n.log $src
  echo "$n exit $rc $(date +%T)"
done
