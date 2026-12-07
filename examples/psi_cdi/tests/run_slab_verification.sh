#!/bin/bash
# V1 and V2 on ../advecting_slab_1d/advecting_slab_1d.f90 (CPU: N = 12 is above the CUDA kernels' cap), then
# slab_verification.py. V1: the slab at rest, whose exact solution is the initial CDI equilibrium; V2: translating
# at u = 1 for one period. Fixed epsilon = 0.01 (epsilon/H = 0.1), N = 8, 10, 12, dt = 5e-5, t = 1.
set -u
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
source ../common/manifest.sh
[ -f logs/slab_box.nmsh ] || (cd logs && genmeshbox 0 1 0 0.1 0 0.1 10 1 1 .true. .true. .true. > /dev/null && mv box.nmsh slab_box.nmsh)
b=logs/build_slab
if [ ! -x $b/neko ] || [ ../common/psi_cdi.f90 -nt $b/neko ] || [ ../advecting_slab_1d/advecting_slab_1d.f90 -nt $b/neko ]; then
  mkdir -p $b && (cd $b && makeneko "$here/../common/psi_cdi.f90" "$here/../advecting_slab_1d/advecting_slab_1d.f90" > build.log 2>&1) \
    || { echo "build failed: $b/build.log"; exit 1; }
fi
for v in v1 v2; do for n in 8 10 12; do
  c=slab_${v}_n$n
  rm -rf logs/output_$c
  $b/neko $c.case > logs/$c.log 2>&1 || { echo "FAIL $c: see logs/$c.log"; exit 1; }
  write_manifest logs/output_$c $b/neko $c.case logs/$c.log ../common/psi_cdi.f90 ../advecting_slab_1d/advecting_slab_1d.f90
done; done
python3 -c 'import pysemtools' 2>/dev/null && py=python3 || py=/lscratch/sieburgh/local/venv-neko/bin/python
$py slab_verification.py
