#!/bin/bash
# The psi-CDI verification set on the CPU build: ./run_tests.sh [unit] [line] [slab]   (default: unit line)
#   unit  U1-U6 (psi_cdi_tests.f90, unit.case): every check logs PASS, the first FAIL stops the run
#   line  V4: redistancing a straight line at N = 4, 6, 8; the drift rate must fall with N
#   slab  V1, V2: the slab at rest and translating at fixed epsilon, N = 8, 10, 12 (../advecting_slab_1d)
# Source ../env/setup-env.sh (or any Neko CPU environment) first. Outputs go to logs/.
set -u
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
mkdir -p logs
modes=${*:-unit line}
command -v makeneko > /dev/null || { echo "no makeneko on PATH: source ../env/setup-env.sh"; exit 1; }
[ -f logs/box2.nmsh ] || (cd logs && genmeshbox 0 1 0 1 0 0.1 2 2 1 .true. .true. .true. > /dev/null && mv box.nmsh box2.nmsh)
[ -f logs/box4.nmsh ] || (cd logs && genmeshbox 0 1 0 1 0 0.1 4 4 1 .false. .true. .true. > /dev/null && mv box.nmsh box4.nmsh)
if [ ! -x logs/build/neko ] || [ ../common/psi_cdi.f90 -nt logs/build/neko ] || [ psi_cdi_tests.f90 -nt logs/build/neko ]; then
  mkdir -p logs/build && (cd logs/build && makeneko "$here/../common/psi_cdi.f90" "$here/psi_cdi_tests.f90" > build.log 2>&1) \
    || { echo "build failed: logs/build/build.log"; exit 1; }
fi
fail=0
for m in $modes; do
  case $m in
    unit)
      logs/build/neko unit.case > logs/unit.log 2>&1 || fail=1
      grep -E '^ *(PASS|FAIL)' logs/unit.log | sed 's/^ *//'
      grep -q 'FAIL' logs/unit.log && fail=1 ;;
    line)
      for n in 4 6 8; do logs/build/neko line_n$n.case > logs/line_n$n.log 2>&1 || fail=1; done
      grep -h '^ *LINE' logs/line_n*.log | sed 's/^ *//' | tee logs/line.txt
      python3 - logs/line.txt <<'PY' || fail=1
import re, sys
d = [float(re.search(r"drift=\s*(\S+)", l).group(1)) for l in open(sys.argv[1])]
ok = len(d) == 3 and d[0] > d[1] > d[2]
print(("PASS" if ok else "FAIL") + " V4 drift falls with N: " + " > ".join("%.3e" % x for x in d))
sys.exit(0 if ok else 1)
PY
      ;;
    slab)
      "$here/run_slab_verification.sh" || fail=1 ;;
  esac
done
exit $fail
