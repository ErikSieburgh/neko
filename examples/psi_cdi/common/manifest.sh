# Sourced by each case's run.sh. write_manifest <outdir> <neko binary> <.case> <run log> <.f90>...
# writes <outdir>/MANIFEST, which post/ requires before it scores an output (post/manifest.py).
write_manifest() {
  local out=$1 bin=$2 case=$3 log=$4; shift 4
  local here; here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
  local commit dirty
  commit=$(git -C "$here" rev-parse --short=12 HEAD 2>/dev/null || echo none)
  dirty=$(git -C "$here" status --porcelain -- "$here/.." 2>/dev/null | grep -q . && echo dirty || echo clean)
  mkdir -p "$out"
  {
    echo "branch_commit = $commit ($dirty)"
    echo "neko_commit = $(grep -m1 -o 'version: [^)]*' "$log" 2>/dev/null) $(grep -m1 -o 'build: [^)]*' "$log" 2>/dev/null)"
    echo "binary_sha256 = $(sha256sum "$bin" | cut -d' ' -f1)"
    echo "case = $case"
    echo "case_sha256 = $(sha256sum "$case" | cut -d' ' -f1)"
    echo "f90_sha256 = $(for f in "$@"; do echo -n "$(basename "$f"):$(sha256sum "$f" | cut -c1-16) "; done)"
    echo "device = $(grep -m1 -E 'Bcknd type' "$log" 2>/dev/null | sed 's/.*: *//') $(grep -m1 -E 'Dev. name' "$log" 2>/dev/null | sed 's/.*: *//')"
    echo "host = $(hostname)"
  } > "$out/MANIFEST"
}
