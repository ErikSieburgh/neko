#!/bin/bash
# The psi-CDI verification set on the CPU build: ./run_tests.sh [unit] [line] [slab]   (default: unit line)
#   unit  U1-U6 (psi_cdi_tests.f90, unit.case): every check logs PASS, the first FAIL stops the run
#   line  V4: redistancing a straight line at N = 4, 6, 8; the drift rate must fall with N
#   slab  V1, V2: the slab at rest and translating at fixed epsilon, N = 8, 10, 12 (../advecting_slab_1d)
#   guards  death tests: each guard in the module, tripped by one edited copy of unit.case, must stop the run with
#         its own error text (logs/guard_<name>.{case,log}). The SVV nullspace and symmetry checks are not here: no
#         input reaches them, they catch a broken operator
# Source ../env/setup-env.sh (or any Neko CPU environment) first. Outputs go to logs/.
set -u
here=$(cd "$(dirname "$0")" && pwd)
cd "$here"
mkdir -p logs
modes=${*:-unit line guards}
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
    guards)
      python3 - <<'PY' || fail=1
import copy, json, re, subprocess, sys
base = json.load(open("unit.case"))
# name: (edits as (dotted path under case, value to set; None deletes the key), expected error text)
G = {
    "gone_key":              ([("cdi.normal", "psi")], "case.cdi.normal is not a key any more"),
    "stray_reinit":          ([("cdi.reinitialize", False)], "case.cdi.reinit is read only with reinitialize = true"),
    "stray_redistancing":    ([("cdi.reinitialize", False), ("cdi.reinit", None)],
                              "case.cdi.redistancing is read only with reinitialize = true"),
    "variable_timestep":     ([("time.variable_timestep", True)], "variable_timestep must be false"),
    "nonpositive_key":       ([("cdi.epsilon", 0.0)], "case.cdi.epsilon must be > 0"),
    "compression_cfl":       ([("test", "guard"), ("guard", "compression_cfl")], "compression CFL"),
    "pseudo_steps":          ([("test", "guard"), ("guard", "pseudo_steps"), ("cdi.redistancing.dtau", 1.0e-9)],
                              "redistancing needs too many pseudo steps"),
    "svv_never_initialised": ([("test", "guard"), ("guard", "svv_never_initialised")], "svv_psi never initialised"),
    "offdiagonal_geometry":  ([("test", "guard"), ("guard", "offdiagonal_geometry")], "svv_local drops G12/G13/G23"),
    "explicit_svv_dt":       ([("test", "guard"), ("guard", "explicit_svv_dt")], "explicit svv_psi needs dt*rho <= 0.4"),
    "cg_not_converged":      ([("test", "guard"), ("guard", "cg_not_converged")],
                              "the weighted SVV solve (CG) did not converge"),
}
bad = 0
for name, (edits, want) in G.items():
    c = copy.deepcopy(base)
    for path, v in edits:
        *head, last = path.split(".")
        d = c["case"]
        for k in head:
            d = d[k]
        if v is None:
            del d[last]
        else:
            d[last] = v
    c["case"]["output_directory"] = f"logs/output_guard_{name}"
    json.dump(c, open(f"logs/guard_{name}.case", "w"), indent=2)
    r = subprocess.run(["logs/build/neko", f"logs/guard_{name}.case"], capture_output=True, text=True)
    out = r.stdout + r.stderr
    open(f"logs/guard_{name}.log", "w").write(out)
    ok = r.returncode != 0 and want in out and "did not stop the run" not in out
    bad += not ok
    print(("PASS" if ok else "FAIL") + f" G {name}: rc {r.returncode}, '{want}'" + ("" if want in out else " not found"))
sys.exit(1 if bad else 0)
PY
      ;;
    slab)
      "$here/run_slab_verification.sh" || fail=1 ;;
  esac
done
exit $fail
