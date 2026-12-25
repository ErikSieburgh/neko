"""measure_sweep.py: E_r, E_s, E_v, E_sharp, boundedness and contour distance for every sweep cell, from its frames and log.

usage: measure_sweep.py <root> [out.csv] [--no-maps]   -> <root>/results.csv, or out.csv (one row per manifest row)

Then it draws the maps, `heatmap.py sweep <csv> <basename of root>`, into figs/ next to the csv. heatmap.py needs
kthviz (../post/style.py); where it is missing, the results stand and the command to draw them elsewhere is printed.

The metrics are post/'s (norms, exact); each cell's output is read with post.io.load_run, which needs the
output/MANIFEST that run_sweep.sh writes. Per cell, the end frame is scored against the exact shape at the frame's
own time t_end (the t = 0 profile at the cell's eps, carried rigidly by the flow): Neko's accumulated time can land
one round-off below T, so it takes one more step and the end frame is at T + dt.
  Rider-Kothe is scored only at T, where the exact shape is the disk again, and E_s there against the marker-advected
  interface (post.exact.rk_interface), as post.score; a run that stops early has worst and zspread only.
  E_r, E_s, E_v   post.norms; E_s with the exact perimeter (post.exact.ZALESAK_PERIMETER, DROP_PERIMETER)
  worst           max over the log's `bnd` lines (under = -phi_min, over = phi_max - 1; the largest over every step) and both
                  frames of max(-phi_min, phi_max - 1, 0)
  zspread         post.norms.zspread at the end frame
  d_mean, d_max   contour error in units of H (post.norms.contour_distance): the phi = 0.5 contour of the element
                  polynomials (mid z-layer) against the exact shape. Unlike E_s it does not depend on eps and is not
                  quantised by the GLL nodes.
  d_mean0         d_mean of the t = 0 frame: how far the polynomial through the exact nodal profile is off
  E_sharp         post.norms.E_sharp: the error against the sharp shape, the profile's width included
  status          ok (end frame within one step of T) | partial (as ok, but the manifest's T is only part of the case's
                  full time: worst and zspread only, no shape score) | short | diverged (non-finite, or no end frame) |
                  incomplete | no_manifest (frames but no output/MANIFEST: run `run_sweep.sh manifest <root>`)
  sec             from <root>/timing.txt, else from the cell's manifest.tsv (a job array's record)
"""
import sys, os, re, csv, subprocess
import logging
import numpy as np

logging.disable(logging.INFO)
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.environ.get("NEKO_REPO", os.path.join(HERE, "../../..")))
sys.path.insert(0, os.path.join(REPO, "examples", "psi_cdi"))
from post import exact, io, norms  # noqa: E402

FULL_T = {"zalesak": 2.0, "drop": 2 ** 0.5, "rk": exact.RK_T}
SHAPE = {"zalesak": (exact.zalesak, exact.ZALESAK_PERIMETER), "drop": (exact.drop, exact.DROP_PERIMETER),
         "rk": (lambda t: exact.disk, exact.DISK_PERIMETER)}          # the disk is exact at T only
EXACT = {}


def exact_contour(case, t):
    key = (case, round(t, 12))
    if key not in EXACT:
        EXACT[key] = norms.exact_contour(SHAPE[case][0](t))
    return EXACT[key]


BND_NEW = re.compile(r"^ *bnd\s+\d+\s+t=\s*([-\d.]+)\s+under=\s*(\S+)\s+over=\s*(\S+)")
BND_OLD = re.compile(r"^ *bnd\s+\d+\s+t=\s*([-\d.]+)\s+(\S+)\s+(\S+)\s+(\S+)")


def ffloat(s):
    """A Fortran real as printed: Ew.d drops the E for a 3-digit exponent (1.000-200)."""
    try:
        return float(s)
    except ValueError:
        m = re.fullmatch(r"([-+]?\d*\.\d*)([-+]\d{3})", s)
        if not m:
            raise
        return float(m.group(1) + "E" + m.group(2))


def bnd_violation(line):
    """(t, max(under, over)) of one `bnd` line, or None. Current form: under= -min phi, over= max phi - 1, formed in
    the code, so the overshoot keeps its digits. Older logs print min phi and max phi (4 digits: an overshoot above 1
    below about 5e-5 reads as 0)."""
    m = BND_NEW.match(line)
    if m:
        t, a, b = m.groups()
        conv = lambda u, o: (u, o)
    else:
        m = BND_OLD.match(line)
        if not m:
            return None
        t, a, b, _ = m.groups()
        conv = lambda lo, hi: (-lo, hi - 1)
    try:
        u, o = conv(ffloat(a), ffloat(b))
    except ValueError:
        return float(t), np.inf
    return float(t), max(u, o) if np.isfinite(u) and np.isfinite(o) else np.inf


def log_worst(fn):
    """(max violation over the `bnd` lines, time of the last one); inf at the first non-finite line."""
    w, last = 0.0, None
    if not fn or not os.path.exists(fn):
        return np.nan, None
    for line in open(fn, errors="replace"):
        tv = bnd_violation(line)
        if tv:
            last, v = tv
            if v == np.inf:
                return np.inf, last
            w = max(w, v)
    return w, last


def run_log(d):
    if os.path.exists(os.path.join(d, "run.log")):
        return os.path.join(d, "run.log")
    logs = sorted((os.path.join(d, f) for f in os.listdir(d) if f.endswith(".log")), key=os.path.getsize)
    return logs[-1] if logs else None


def timings(root, man):
    timing = {}
    tf = os.path.join(root, "timing.txt")
    if os.path.exists(tf):
        for line in open(tf):
            p = line.split()
            if len(p) >= 4 and p[0] != "FAILED":
                timing[p[0]] = int(p[3])
    for r in man:
        mt = os.path.join(root, r["case"], r["tag"], "manifest.tsv")
        if r["tag"] not in timing and os.path.exists(mt):
            last = open(mt).read().strip().splitlines()[-1].split("\t")
            w = last[7] if len(last) > 7 else ""
            try:
                timing[r["tag"]] = int(float(w)) if ":" not in w else \
                    sum(int(float(v)) * m for v, m in zip(reversed(w.split(":")), (1, 60, 3600)))
            except ValueError:
                pass
    return timing


def measure(root, r, timing):
    d = os.path.join(root, r["case"], r["tag"])
    eps, T = float(r["eps"]), float(r["T"])
    H = 1 / round(float(r["xi_h"]) / eps)      # the manifest holds eps/H and eps
    worst, tlast = log_worst(run_log(d))
    row = dict(case=r["case"], tag=r["tag"], rep=r.get("rep", "0"), xi_h=r["xi_h"], xi=r["xi"], gamma=r["gamma"],
               E_r="", E_s="", E_v="", worst=worst, zspread="", d_mean="", d_max="", d_mean0="", t_end="",
               t_log=tlast, status="", sec=timing.get(r["tag"], ""), E_sharp="")
    out = os.path.join(d, "output")
    nframes = len([f for f in os.listdir(out) if re.match(r"field0\.f\d{5}$", f)]) if os.path.isdir(out) else 0
    if nframes < 2:
        row["status"] = "diverged" if worst == np.inf else "incomplete"
        return row
    try:
        run = io.load_run(out)
    except FileNotFoundError:
        row["status"] = "no_manifest"
        return row
    t0, phi0, _ = run.frame(0)
    t1, phi, _ = run.frame(len(run.files) - 1)
    if not np.isfinite(phi).all():
        row["status"] = "diverged"
        return row
    done = abs(t1 - T) < 1.01 * float(r["dt"])
    if T < FULL_T[r["case"]] * (1 - 1e-6) or (r["case"] == "rk" and not done):
        row.update(t_end=t1, worst=max(worst, norms.violation(phi), norms.violation(phi0)), zspread=norms.zspread(phi),
                   status="partial" if done else "short")
        return row
    shape, per = SHAPE[r["case"]]
    x, y = run.msh.x, run.msh.y
    phi_e = exact.phase(shape(t1)(x, y), eps)
    H_e = norms.heaviside(phi_e - 0.5)
    if r["case"] == "rk":
        H_e, per = exact.inside(exact.rk_interface(t1), x, y)
    dm, dx = norms.contour_distance(norms.contour(run, phi), exact_contour(r["case"], t1), H)
    dm0, _ = norms.contour_distance(norms.contour(run, phi0), exact_contour(r["case"], t0), H)
    row.update(E_r=norms.E_r(phi, phi_e, run), E_s=norms.E_s(phi, H_e, run, per),
               E_v=norms.E_v(phi, phi0, phi_e, run), t_end=t1,
               worst=max(worst, norms.violation(phi), norms.violation(phi0)),
               zspread=norms.zspread(phi), d_mean=dm, d_max=dx, d_mean0=dm0,
               status="ok" if done else "short", E_sharp=norms.E_sharp(phi, shape(t1), run))
    return row


def draw_maps(csvfn, root):
    """heatmap.py on the results, in its own process: a missing kthviz must not cost the csv."""
    cmd = [sys.executable, os.path.join(HERE, "heatmap.py"), "sweep", csvfn, os.path.basename(root.rstrip("/"))]
    sys.stdout.flush()
    if subprocess.run(cmd).returncode:
        print("maps not drawn; with kthviz, run:", " ".join(cmd))


def main():
    args = [a for a in sys.argv[1:] if a != "--no-maps"]
    root = os.path.abspath(args[0])
    man = list(csv.DictReader(open(os.path.join(root, "manifest.csv"))))
    timing = timings(root, man)
    out = [measure(root, r, timing) for r in man]
    outfn = os.path.abspath(args[1]) if len(args) > 1 else os.path.join(root, "results.csv")
    with open(outfn, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    for row in out:
        print(f"{row['tag']:<32} {row['status']:<11} E_s {row['E_s']!s:>12.10} E_r {row['E_r']!s:>12.10} "
              f"d_mean {row['d_mean']!s:>10.8} d_max {row['d_max']!s:>10.8} worst {row['worst']!s:>10.8} "
              f"sec {row['sec']}")
    print("wrote", outfn)
    if "--no-maps" not in sys.argv:
        draw_maps(outfn, root)


if __name__ == "__main__":
    main()
