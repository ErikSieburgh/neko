#!/bin/bash
# redistance_circles: build the user file and run its cases. ./run.sh [name ...]   (default: every .case here)
# Source ../env/setup-env-cuda.sh (or setup-env.sh) first. Outputs go to logs/output_<name>, each with a MANIFEST
# (../common/manifest.sh) that ../post/ requires; run logs to logs/<name>.log.
set -u
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
source ../common/manifest.sh
command -v makeneko > /dev/null || { echo "no makeneko on PATH: source ../env/setup-env-cuda.sh"; exit 1; }
mkdir -p logs
[ -f box_h5.nmsh ] || { genmeshbox -2 2 -2 2 -0.1 0 20 20 1 .false. .false. .true. > logs/genmeshbox_box_h5.log && mv box.nmsh box_h5.nmsh; }
[ -f box_h10.nmsh ] || { genmeshbox -2 2 -2 2 -0.1 0 40 40 1 .false. .false. .true. > logs/genmeshbox_box_h10.log && mv box.nmsh box_h10.nmsh; }
[ -f box_h20.nmsh ] || { genmeshbox -2 2 -2 2 -0.1 0 80 80 1 .false. .false. .true. > logs/genmeshbox_box_h20.log && mv box.nmsh box_h20.nmsh; }
src="../common/psi_cdi.f90 redistance_circles.f90"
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
