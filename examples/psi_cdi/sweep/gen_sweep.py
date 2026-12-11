"""gen_sweep.py: the (eps/H, gamma/u_max) sweep at one N for Zalesak's disk and the diagonal drop.

usage: gen_sweep.py <grid> <out_root> --N N [--c0 C]     grid: pilot (3x3) | full (7x7 plus repeats)
  eps/H: 7 log-spaced in [0.1, 0.6]; gamma/u_max: 7 in [1/32, 2], a factor 2 apart.
  full adds repeat cells (rep = 1, tag suffix _r, dt x 0.99875): per gamma column the first eps/H row the 1D
  surrogate at this N predicts bounded (7 per case); surrogate_map_N<N>.npz must exist (surrogate1d.py map).
  writes <out_root>/<case>/<tag>/<tag>.case for case in {zalesak, drop}, and <out_root>/manifest.csv
  (one row per cell: case, tag, eps/H, gamma, eps, dt, end time, steps, C_comp, c0, git hash, source hashes,
  base .case). run_sweep.sh builds one binary per case and records its hash in <out_root>/binaries.txt.

Held fixed in every cell:
  N (--N), H = 1/50 (box.nmsh, 50x50x1 on the unit square, made by run_sweep.sh build), dealias on, BDF3/EXT3;
  dt: the N = 5 step count scaled by h_GLL,min(5) / h_GLL,min(N) and rounded up to a multiple of 100, so the
    advective CFL is at most N = 5's and the compression number at the largest gamma of the full grid stays
    gamma u_max dt / h_GLL,min <= 0.05 (the limit psi_cdi.f90 enforces); the pilot cells run at the full grid's dt;
  end time: one rotation (Zalesak, t = 2) or one diagonal period (drop, t = sqrt(2)); frames at t = 0 and the end;
  reinitialize false (psi at t = 0 is the inverse tanh map of phi, then transported); svv_psi c0 (--c0, default
  0.1) at N/2;
  phi's solver absolute tolerance 1e-12 (1e-6 leaves a z-dependent error in phi);
  the `bnd` log line (phi's undershoot, overshoot, mass drift) every 100 steps (LOG_EVERY in psi_cdi.f90).
"""
import sys, os, json, copy, csv, hashlib, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# NEKO_REPO: the repository root (base .case files and user files are read from it, never written).
# Default: the checkout around this folder (examples/psi_cdi/sweep).
REPO = os.path.abspath(os.environ.get("NEKO_REPO", os.path.join(HERE, "../../..")))
PSI = os.path.join(REPO, "examples", "psi_cdi")
COMMON = os.path.join(PSI, "common", "psi_cdi.f90")
N = int(sys.argv[sys.argv.index("--N") + 1])
H = 1 / 50


def hmin_gll(n):
    from numpy.polynomial import legendre as L
    r = np.sort(L.Legendre.basis(n).deriv().roots().real)
    return (1 + r[0]) / 2 * H                 # first interior node to the element edge


HMIN = hmin_gll(N)                       # N = 5: 0.11747233803526763 H


def nsteps_for(n5):
    return int(np.ceil(n5 * hmin_gll(5) / HMIN / 100) * 100)


XI_H = np.round(np.geomspace(0.1, 0.6, 7), 4)
GAM = np.round(np.geomspace(0.03125, 2.0, 7), 5)
PILOT = ([0, 3, 6], [2, 4, 6])           # indices into XI_H, GAM: the cells of pilots/pilot_N*.csv
REP_DT = 0.99875                           # repeat cells: dt x 0.99875 (T/dt kept an integer), the noise floor


def repeat_cells():
    """Per gamma column, the first eps/H row the 1D surrogate at this N predicts bounded (worst <= 1e-6): one cell
    per column at the predicted edge."""
    S = np.load(os.path.join(HERE, f"surrogate_map_N{N}.npz"))
    assert np.allclose(S["gamma"], GAM) and np.allclose(S["xi_h"], XI_H), "surrogate grid differs from the sweep grid"
    out = []
    for j in range(len(GAM)):
        ok = np.where(S["worst"][:, j] <= 1e-6)[0]
        i = int(ok[0]) if ok.size else len(XI_H) - 1
        out.append((i, j))
    return out


CASES = {
    # name: (base case, user file, u_max, end time, steps)
    "zalesak": (os.path.join(PSI, "zalesak_disk", "zalesak_e0p2449_g0p5.case"),
                os.path.join(PSI, "zalesak_disk", "zalesak_disk.f90"),
                np.pi / np.sqrt(2), 2.0, nsteps_for(80000)),
    "drop": (os.path.join(PSI, "advecting_drop", "drop_e0p2449_g0p5.case"),
             os.path.join(PSI, "advecting_drop", "advecting_drop.f90"),
             1.0, np.sqrt(2), nsteps_for(28800)),
}


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:12]


def main():
    grid, root = sys.argv[1], os.path.abspath(sys.argv[2])
    if grid not in ("pilot", "full"):
        sys.exit(f"grid must be pilot or full, not {grid}")
    c0 = float(sys.argv[sys.argv.index("--c0") + 1]) if "--c0" in sys.argv else 0.1
    ii, jj = PILOT if grid == "pilot" else (range(7), range(7))
    git = subprocess.run(["git", "-C", REPO, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", REPO, "status", "--porcelain", "--untracked-files=no"],
                           capture_output=True, text=True).stdout.strip()
    rows = []
    for name, (base, f90, umax, T, nsteps) in CASES.items():
        dt = T / nsteps
        ccomp = GAM.max() * umax * dt / HMIN
        assert ccomp <= 0.05, (name, ccomp)
        cfg0 = json.load(open(base))
        cells = [(i, j, 0) for i in ii for j in jj] + ([(i, j, 1) for i, j in repeat_cells()] if grid == "full" else [])
        for i, j, rep in cells:
            ns = nsteps if not rep else int(round(nsteps / REP_DT))
            dt = T / ns
            xh, g = float(XI_H[i]), float(GAM[j])
            tag = f"{name}_x{xh:.4f}_g{g:.5f}".replace(".", "p") + ("_r" if rep else "")
            d = os.path.join(root, name, tag)
            os.makedirs(d, exist_ok=True)
            cfg = copy.deepcopy(cfg0)
            c = cfg["case"]
            c["mesh_file"] = "../../box.nmsh"
            c["output_directory"] = "output"
            c["time"].update(end_time=T, timestep=dt, variable_timestep=False)
            c["numerics"].update(polynomial_order=N, time_order=3, dealias=True)
            c["fluid"]["output_value"] = T
            c["cdi"] = {"epsilon": xh * H, "gamma": g, "svv_psi": {"nsvv_ratio": 2.0, "c0": c0},
                        "reinitialize": False}
            for s in c["scalars"]:
                if s["name"] == "s":
                    s["solver"]["absolute_tolerance"] = 1e-12
            json.dump(cfg, open(os.path.join(d, tag + ".case"), "w"), indent=4)
            rows.append(dict(case=name, tag=tag, N=N, rep=rep, xi_h=xh, xi=round(N * xh, 4), gamma=g, eps=xh * H, dt=dt,
                             T=T, steps=ns, C_comp_max=round(ccomp, 4), C_comp=round(g * umax * dt / HMIN, 4), c0=c0,
                             git=git + ("+dirty" if dirty else ""), src_sha=sha(f90), common_sha=sha(COMMON),
                             base=os.path.relpath(base, REPO)))
    with open(os.path.join(root, "manifest.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for name, (_, _, umax, T, ns) in CASES.items():
        print(f"{name}: N {N} steps {ns} dt {T/ns:.4e} C_comp_max {GAM.max()*umax*(T/ns)/HMIN:.4f} "
              f"adv CFL u_max dt/hmin {umax*(T/ns)/HMIN:.4f}")
    print(f"wrote {len(rows)} cells under {root}")


if __name__ == "__main__":
    main()
