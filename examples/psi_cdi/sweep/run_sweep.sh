#!/bin/bash
# run_sweep.sh: build and run the sweep cells written by gen_sweep.py.
#
#   ./run_sweep.sh build <root>     write <root>/box.nmsh (genmeshbox, KxKx1 on the unit square, as the cases'
#                                   run.sh do; K = 1/H from the manifest), makeneko each case into <root>/<case>/neko from its two sources
#                                   (common/psi_cdi.f90 and the case's .f90, copied next to the binary), record the
#                                   binary's hash in <root>/binaries.txt, link it as ./neko into every cell dir and
#                                   write <root>/dirlist.txt (manifest order). Run it where the cells will run:
#                                   makeneko builds for that machine's architecture.
#   ./run_sweep.sh cell <root> <k>  run manifest row k (1-based) here, then write its output/MANIFEST; exits with the
#                                   run's code, after noting a failure in <root>/timing.txt
#   ./run_sweep.sh all <root>       every row, one after another, then `measure`; exits 1 if a row failed
#   ./run_sweep.sh measure <root>   measure_sweep.py: <root>/results.csv, then the maps in <root>/figs/
#   ./run_sweep.sh maps <root>      only the maps, from <root>/results.csv (heatmap.py sweep, tag = basename of root)
#   ./run_sweep.sh manifest <root>  write output/MANIFEST in every cell that has an output dir and a log (for cells
#                                   run by another launcher, e.g. a job array over dirlist.txt); post/ scores only
#                                   manifested outputs
#
# NEKO_REPO: the repository root the sources come from (default: the checkout around this folder). The Neko
# environment (makeneko, genmeshbox, mpirun) must be on PATH: source ../env/setup-env-cuda.sh or the machine's script.
# LAUNCH: the launcher of one cell (default: mpirun --bind-to none -np 1); arrhenius.slurm sets an srun step.
# PYTHON: the interpreter for measure and maps (default python3); it needs numpy, matplotlib and, for the maps, kthviz.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
REPO="${NEKO_REPO:-$(cd "$HERE/../../.." && pwd)}"
PSI="$REPO/examples/psi_cdi"
PY="${PYTHON:-python3}"
source "$PSI/common/manifest.sh"
cmd=$1; root=$(cd "$2" && pwd)
nrows() { echo $(( $(wc -l < "$root/manifest.csv") - 1 )); }
cases() { tail -n +2 "$root/manifest.csv" | cut -d, -f1 | sort -u; }

# elems: K = 1/H, the elements per side, from every manifest row as (eps/H)/eps; one root holds one H.
elems() {
  awk -F, 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
           { k = int($c["xi_h"] / $c["eps"] + 0.5); if (NR > 2 && k != K) { bad = 1; exit } K = k }
           END { if (bad || K < 1) { print "manifest.csv: no single H" > "/dev/stderr"; exit 1 } print K }' "$root/manifest.csv"
}

f90_of() {
  case $1 in
    zalesak) echo "$PSI/zalesak_disk/zalesak_disk.f90";;
    drop) echo "$PSI/advecting_drop/advecting_drop.f90";;
    rk) echo "$PSI/rider_kothe/rider_kothe.f90";;
    *) echo "unknown case $1" >&2; exit 1;;
  esac
}

# The run log of a cell: run.log (this script), else the largest *.log there (another launcher).
log_of() {
  if [ -f "$1/run.log" ]; then echo "$1/run.log"; else ls -S "$1"/*.log 2> /dev/null | head -1 || true; fi
}

# manifest_cell <case> <tag>: output/MANIFEST of one cell, from the sources built next to its binary.
manifest_cell() {
  local d="$root/$1/$2" log
  log=$(log_of "$d")
  [ -d "$d/output" ] && [ -n "$log" ] || return 0
  write_manifest "$d/output" "$root/$1/neko" "$d/$2.case" "$log" \
    "$root/$1/psi_cdi.f90" "$root/$1/$(basename "$(f90_of "$1")")"
}

case $cmd in
  build)
    K=$(elems)
    [ -f "$root/box.nmsh" ] || \
      (cd "$root" && genmeshbox 0 1 0 1 -0.1 0 "$K" "$K" 1 .true. .true. .true. > genmeshbox.log 2>&1)
    for c in $(cases); do
      f90=$(f90_of "$c")
      (cd "$root/$c" && cp "$PSI/common/psi_cdi.f90" "$f90" . && { [ -f neko ] && mv neko neko.prev || true; } \
        && makeneko psi_cdi.f90 "$(basename "$f90")" > build.log 2>&1) \
        || { echo "build failed: $root/$c/build.log"; exit 1; }
      h=$(sha256sum "$root/$c/neko" | cut -c1-12)
      echo "$c $h $(command -v makeneko)" >> "$root/binaries.txt"
      echo "built $c: $h"
    done
    : > "$root/dirlist.txt"
    tail -n +2 "$root/manifest.csv" | while IFS=, read -r c tag _; do
      ln -sf "../neko" "$root/$c/$tag/neko"
      echo "$root/$c/$tag" >> "$root/dirlist.txt"
    done
    echo "dirlist: $(wc -l < "$root/dirlist.txt") cells"
    ;;
  cell)
    k=$3
    row=$(sed -n "$((k + 1))p" "$root/manifest.csv")
    c=$(echo "$row" | cut -d, -f1); tag=$(echo "$row" | cut -d, -f2)
    d="$root/$c/$tag"
    t0=$(date +%s); rc=0
    # --bind-to none: Open MPI's default binds the rank to core 0, and every cell would share it.
    (cd "$d" && ${LAUNCH:-mpirun --bind-to none -np 1} "$root/$c/neko" "$tag.case" > run.log 2>&1) \
      || { rc=$?; echo "FAILED $tag" >> "$root/timing.txt"; }
    echo "$tag $t0 $(date +%s) $(( $(date +%s) - t0 )) $(hostname)" >> "$root/timing.txt"
    manifest_cell "$c" "$tag"
    exit "$rc"
    ;;
  all)
    bad=0
    for k in $(seq 1 "$(nrows)"); do "$0" cell "$root" "$k" || bad=1; done
    echo done
    "$0" measure "$root"
    exit "$bad"
    ;;
  measure)
    "$PY" "$HERE/measure_sweep.py" "$root"
    ;;
  maps)
    "$PY" "$HERE/heatmap.py" sweep "$root/results.csv" "$(basename "$root")"
    ;;
  manifest)
    tail -n +2 "$root/manifest.csv" | while IFS=, read -r c tag _; do manifest_cell "$c" "$tag"; done
    echo "MANIFESTs: $(ls "$root"/*/*/output/MANIFEST 2> /dev/null | wc -l) of $(nrows) cells"
    ;;
  *)
    echo "usage: $0 build|cell|all|measure|maps|manifest <root> [k]" >&2; exit 1
    ;;
esac
