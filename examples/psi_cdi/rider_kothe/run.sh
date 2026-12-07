#!/bin/bash
# rider_kothe: build the user file and run its cases. ./run.sh [name ...]   (default: every .case here)
# Source ../env/setup-env-cuda.sh (or setup-env.sh) first. Outputs go to logs/output_<name>, each with a MANIFEST
# (../common/manifest.sh) that ../post/ requires; run logs to logs/<name>.log.
set -u
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
source ../common/manifest.sh
command -v makeneko > /dev/null || { echo "no makeneko on PATH: source ../env/setup-env-cuda.sh"; exit 1; }
mkdir -p logs
[ -f box_h32.nmsh ] || { genmeshbox 0 1 0 1 -0.1 0 32 32 1 .true. .true. .true. > logs/genmeshbox_box_h32.log && mv box.nmsh box_h32.nmsh; }
[ -f box_h64.nmsh ] || { genmeshbox 0 1 0 1 -0.1 0 64 64 1 .true. .true. .true. > logs/genmeshbox_box_h64.log && mv box.nmsh box_h64.nmsh; }
[ -f box_h128.nmsh ] || { genmeshbox 0 1 0 1 -0.1 0 128 128 1 .true. .true. .true. > logs/genmeshbox_box_h128.log && mv box.nmsh box_h128.nmsh; }
src="../common/psi_cdi.f90 rider_kothe.f90"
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
