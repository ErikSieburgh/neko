"""gen_sweep.py: the (xi, gamma/u_max) sweep at one N for Zalesak's disk and the diagonal drop; Rider-Kothe ladders.

usage: gen_sweep.py <grid> <out_root> --N N [--H 1/K] [--c0 C] [--case drop|zalesak|rk] [--low n]
                                                 grid: pilot (3x3) | full (7x7 plus repeats) | ladder | edge | hcheck
  xi = N eps/H = eps/(H/N), eps over the mean GLL spacing: 7 log-spaced in [0.5, 3], the same at every N, so
  eps = xi H/N; gamma/u_max: 7 in [1/32, 2], a factor 2 apart. At N = 5 the grid is eps/H in [0.1, 0.6].
  full adds repeat cells (rep = 1, tag suffix _r, dt x 0.99875): per gamma column the first xi row at or above
  the smallest xi the 1D surrogate at this N predicts bounded (7 per case); surrogate_map_N<N>.npz must exist
  (surrogate1d.py map; its rows are eps/H, read here as xi = N eps/H).
  ladder (the fold test, README): one case (--case, default drop), six xi x1.2 apart per gamma, centred
  (geometric mean) on the extremes of three predictions of the bounded edge xi*(N) = xi*_5 r(N), r = 1 (fold on xi),
  N/5 (on eps/H), N h_min(N) / (5 h_min(5)) (on eps/h_GLL,min). LADDER gives the gamma/u_max columns and xi*_5:
  the drop (stage 1) at 1/8 and 1 from the 1D surrogate's N = 5 edge (surrogate_curve_N5.npz, surrogate1d.py curve);
  Zalesak (stage 2) at 1/8 from ZALESAK_XI5. No repeat cells.
  ladder --case rk (README, Rider-Kothe at other N): Rider-Kothe at 1/8 and 1, centred the same way on its measured
  N = 5 edges; at N = 5 the rungs already run on egidius. H = 1/64 unless --H; only this grid writes it.
  edge (README, The edge ladders): the drop at all seven gamma/u_max, ten xi x1.1 apart: eight centred (geometric mean)
  on the 1D surrogate's 1e-12 edge at this N and gamma (surrogate_curve_N<N>.npz) and two below, for the 1e-6 edge
  (--low n: n below). 70 cells. Only the first 5 % of the period runs, as in hcheck.
  hcheck (README, The H check): N = 5, gamma/u_max 1/8, at the --H given; both cases on rungs of the H = 1/50 ladder
  (HCHECK), so every cell has its H = 1/50 partner. The drop runs only the first 5 % of its period: that sets its
  worst overshoot, and measure_sweep.py gives such a cell no shape score.
  writes <out_root>/<case>/<tag>/<tag>.case for case in {zalesak, drop}, and <out_root>/manifest.csv
  (one row per cell: case, tag, eps/H, xi, gamma, eps, dt, end time, steps, C_comp, c0, git hash, source hashes,
  base .case). run_sweep.sh builds one binary per case and records its hash in <out_root>/binaries.txt.

Held fixed in every cell:
  N (--N), H (--H, default 1/50: box.nmsh, 50x50x1 on the unit square, made by run_sweep.sh build, which reads the
    elements per side off the manifest as eps/H over eps), dealias on, BDF3/EXT3;
  Rider-Kothe keeps its own case file's settings: BDF2/EXT2, T = 8, psi re-initialized every 0.5 with the pseudo step
    H/(N+1); its step count is a multiple of 400, so every event and the frames (t = 0, T/2, T) fall on a step;
  dt: the N = 5, H = 1/50 step count (Rider-Kothe: H = 1/64) scaled by h_GLL,min(5) / h_GLL,min(N) and by (1/50) / H, rounded up to a
    multiple of 100, so the
    advective CFL is at most N = 5's and the compression number at the largest gamma of the full grid stays
    gamma u_max dt / h_GLL,min <= 0.05 (the limit psi_cdi.f90 enforces); the pilot cells run at the full grid's dt;
  end time: one rotation (Zalesak, t = 2) or one diagonal period (drop, t = sqrt(2)) or T = 8 (Rider-Kothe), except edge's and hcheck's drop; frames
    at t = 0 and the end;
  reinitialize false but for Rider-Kothe (psi at t = 0 is the inverse tanh map of phi, then transported); svv_psi c0 (--c0, default
  0.1) at N/2;
  phi's solver absolute tolerance 1e-12 (1e-6 leaves a z-dependent error in phi);
  the `bnd` log line every 100 steps (LOG_EVERY in psi_cdi.f90): phi's largest undershoot and overshoot over those
  steps, and the mass drift.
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
LCASE = sys.argv[sys.argv.index("--case") + 1] if "--case" in sys.argv else "drop"      # ladder's case
K = int(sys.argv[sys.argv.index("--H") + 1].removeprefix("1/")) if "--H" in sys.argv else 64 if LCASE == "rk" else 50
# K: elements per side
H = 1 / K


def hmin_gll(n):
    from numpy.polynomial import legendre as L
    r = np.sort(L.Legendre.basis(n).deriv().roots().real)
    return (1 + r[0]) / 2 * H                 # first interior node to the element edge


HMIN = hmin_gll(N)                       # N = 5: 0.11747233803526763 H


def nsteps_for(n5, k5=50, m=100):
    """Steps of a full run, from the N = 5, H = 1/k5 count, rounded up to a multiple of m."""
    return int(np.ceil(n5 * K / k5 * hmin_gll(5) / HMIN / m) * m)


XI = np.round(5 * np.round(np.geomspace(0.1, 0.6, 7), 4), 4)   # xi = N eps/H; at N = 5 the old eps/H grid exactly
GAM = np.round(np.geomspace(0.03125, 2.0, 7), 5)
PILOT = ([0, 3, 6], [2, 4, 6])           # indices into XI, GAM (pilots/pilot_N*.csv ran eps/H 0.1, 0.2449, 0.6 at every N)
# Zalesak's xi*(5) at gamma/u_max 1/8, for centring only: the drop's measured edges at N = 5 (1.2711 at 1/8, 0.8108
# at 1; README, The fold test), log-interpolated in gamma to gamma/|u| at the disk's fastest point, r = 0.4 from the
# rotation centre: (1/8) u_max / (0.4 pi) = 0.221.
ZALESAK_XI5 = round(1.2711 * (0.8108 / 1.2711) ** (np.log(1 / (0.4 * np.sqrt(2))) / np.log(8)), 4)
LADDER = {"drop": {0.125: None, 1.0: None},       # ladder: gamma/u_max -> xi*_5 (None: the surrogate's)
          "zalesak": {0.125: ZALESAK_XI5},
          "rk": {0.125: 2.2289, 1.0: 1.3214}}     # measured at N = 5, H = 1/64 (README, Three checks on egidius)
RK_XI5 = np.array([1.0, 1.25, 1.5625, 1.9531, 2.4414, 3.0518])   # the N = 5 rungs those edges come from
LADDER_STEP = 1.2                          # ladder: ratio of neighbouring xi
HCHECK = {"zalesak": (slice(0, 5), 1.0),   # hcheck: rungs of the N = 5 ladder at gamma/u_max 1/8, fraction of T run
          "drop": (slice(0, 5), 0.05)}
EDGE_STEP, EDGE_RUNGS, EDGE_LOW, EDGE_PART = 1.1, 8, 2, 0.05     # edge: xi ratio, rungs, rungs below, fraction of T
REP_DT = 0.99875                           # repeat cells: dt x 0.99875 (T/dt kept an integer), the noise floor


def repeat_cells():
    """Per gamma column, the first xi row at or above the smallest xi the 1D surrogate at this N predicts bounded
    (worst <= 1e-6): one cell per column at the predicted edge."""
    S = np.load(os.path.join(HERE, f"surrogate_map_N{N}.npz"))
    assert np.allclose(S["gamma"], GAM), "surrogate gamma grid differs from the sweep grid"
    xs = N * S["xi_h"]
    out = []
    for j in range(len(GAM)):
        ok = np.where(S["worst"][:, j] <= 1e-6)[0]
        up = np.where(XI >= xs[ok[0]] * (1 - 1e-9))[0] if ok.size else []
        out.append((int(up[0]) if len(up) else len(XI) - 1, j))
    return out


def ladder_ratios(n):
    """xi*(n) / xi*(5) under each fold hypothesis: xi, eps/H, eps/h_GLL,min."""
    return {"xi": 1.0, "eps/H": n / 5, "eps/hmin": n * hmin_gll(n) / (5 * hmin_gll(5))}


def ladder_xi(case, g):
    """Six xi x LADDER_STEP apart, centred on the extremes of the three predicted xi* at this N and gamma."""
    a = LADDER[case][g]
    if case == "rk" and N == 5:
        return RK_XI5
    if a is None:
        S = np.load(os.path.join(HERE, "surrogate_curve_N5.npz"))
        a = float(S["xi_star"][list(np.round(S["gamma"], 5)).index(g)])
    r = ladder_ratios(N).values()
    c = a * np.sqrt(min(r) * max(r))
    return np.round(c * LADDER_STEP ** (np.arange(6) - 2.5), 4)


def edge_xi(low):
    """gamma/u_max -> the edge ladder's xi: EDGE_RUNGS centred on the surrogate's 1e-12 edge, and `low` more below."""
    S = np.load(os.path.join(HERE, f"surrogate_curve_N{N}.npz"))
    assert np.allclose(S["gamma"], GAM), "surrogate gamma grid differs from the sweep grid"
    c = S["edge"][list(S["bounds"]).index(1e-12)]
    return {float(g): np.round(a * EDGE_STEP ** (np.arange(-low, EDGE_RUNGS) - (EDGE_RUNGS - 1) / 2), 4)
            for g, a in zip(GAM, c)}


CASES = {
    # name: (base case, user file, u_max, end time, steps)
    "zalesak": (os.path.join(PSI, "zalesak_disk", "zalesak_e0p2449_g0p5.case"),
                os.path.join(PSI, "zalesak_disk", "zalesak_disk.f90"),
                np.pi / np.sqrt(2), 2.0, nsteps_for(80000)),
    "drop": (os.path.join(PSI, "advecting_drop", "drop_e0p2449_g0p5.case"),
             os.path.join(PSI, "advecting_drop", "advecting_drop.f90"),
             1.0, np.sqrt(2), nsteps_for(28800)),
    "rk": (os.path.join(PSI, "rider_kothe", "rk_h64_g0p5.case"),
           os.path.join(PSI, "rider_kothe", "rider_kothe.f90"),
           1.0, 8.0, nsteps_for(100000, 64, 400)),
}


def sha(path):
    return hashlib.sha256(open(path, "rb").read()).hexdigest()[:12]


def main():
    grid, root = sys.argv[1], os.path.abspath(sys.argv[2])
    if grid not in ("pilot", "full", "ladder", "edge", "hcheck"):
        sys.exit(f"grid must be pilot, full, ladder, edge or hcheck, not {grid}")
    if grid == "hcheck" and (N != 5 or K == 50):
        sys.exit("hcheck is N = 5 at an H other than 1/50 (the ladder's)")
    c0 = float(sys.argv[sys.argv.index("--c0") + 1]) if "--c0" in sys.argv else 0.1
    if LCASE == "rk" and grid != "ladder":
        sys.exit("Rider-Kothe has only the ladder grid")
    low = int(sys.argv[sys.argv.index("--low") + 1]) if "--low" in sys.argv else EDGE_LOW
    only = {"ladder": LCASE, "edge": "drop"}.get(grid)
    part = {"edge": {"drop": EDGE_PART}, "hcheck": {c: p for c, (_, p) in HCHECK.items()}}.get(grid, {})
    ii, jj = PILOT if grid == "pilot" else (range(7), range(7))
    git = subprocess.run(["git", "-C", REPO, "rev-parse", "--short", "HEAD"], capture_output=True, text=True).stdout.strip()
    dirty = subprocess.run(["git", "-C", REPO, "status", "--porcelain", "--untracked-files=no"],
                           capture_output=True, text=True).stdout.strip()
    rows = []
    for name, (base, f90, umax, T, nsteps) in CASES.items():
        if name != only if only else name == "rk":
            continue
        dt = T / nsteps
        ccomp = (max(LADDER["rk"]) if name == "rk" else GAM.max()) * umax * dt / HMIN
        assert ccomp <= 0.05, (name, ccomp)
        cfg0 = json.load(open(base))
        if name in part:
            T, nsteps = T * part[name], int(round(nsteps * part[name]))
        if grid == "hcheck":
            cells = [(float(x), 0.125, 0) for x in ladder_xi(name, 0.125)[HCHECK[name][0]]]
        elif grid == "edge":
            cells = [(float(x), g, 0) for g, xs in edge_xi(low).items() for x in xs]
        elif grid == "ladder":
            cells = [(float(x), g, 0) for g in LADDER[name] for x in ladder_xi(name, g)]
        else:
            cells = [(float(XI[i]), float(GAM[j]), 0) for i in ii for j in jj] + \
                ([(float(XI[i]), float(GAM[j]), 1) for i, j in repeat_cells()] if grid == "full" else [])
        for xi, g, rep in cells:
            ns = nsteps if not rep else int(round(nsteps / REP_DT))
            dt = T / ns
            xh = round(xi / N, 10)                # eps/H; rounded so N = 5 gives the old eps/H bit for bit
            assert round(round(xh, 6) / (xh * H)) == K, (xi, K)   # what build and measure_sweep.py read back
            tag = f"{name}_x{xi:.4f}_g{g:.5f}".replace(".", "p") + ("_r" if rep else "")
            d = os.path.join(root, name, tag)
            os.makedirs(d, exist_ok=True)
            cfg = copy.deepcopy(cfg0)
            c = cfg["case"]
            c["mesh_file"] = "../../box.nmsh"
            c["output_directory"] = "output"
            c["time"].update(end_time=T, timestep=dt, variable_timestep=False)
            c["numerics"].update(polynomial_order=N, time_order=2 if name == "rk" else 3, dealias=True)
            c["fluid"]["output_value"] = T / 2 if name == "rk" else T
            cdi = {"epsilon": xh * H, "gamma": g, "svv_psi": {"nsvv_ratio": 2.0, "c0": c0}, "reinitialize": False}
            if name == "rk":                      # the case's own events; the pseudo step is H/(N+1)
                cdi = {**c["cdi"], **cdi, "reinitialize": True}
                cdi["redistancing"]["dtau"] = H / (N + 1)
                assert (ns * cdi["reinit"]["interval"] / T) % 1 == 0, ns
            c["cdi"] = cdi
            for s in c["scalars"]:
                if s["name"] == "s":
                    s["solver"]["absolute_tolerance"] = 1e-12
            json.dump(cfg, open(os.path.join(d, tag + ".case"), "w"), indent=4)
            rows.append(dict(case=name, tag=tag, N=N, rep=rep, xi_h=round(xh, 6), xi=xi, gamma=g, eps=xh * H, dt=dt,
                             T=T, steps=ns, C_comp_max=round(ccomp, 4), C_comp=round(g * umax * dt / HMIN, 4), c0=c0,
                             git=git + ("+dirty" if dirty else ""), src_sha=sha(f90), common_sha=sha(COMMON),
                             base=os.path.relpath(base, REPO)))
    with open(os.path.join(root, "manifest.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    for name, (_, _, umax, T, ns) in CASES.items():
        if name != only if only else name == "rk":
            continue
        if name in part:
            T, ns = T * part[name], int(round(ns * part[name]))
        print(f"{name}: N {N} steps {ns} dt {T/ns:.4e} C_comp_max {rows[-1]['C_comp_max']:.4f} "
              f"adv CFL u_max dt/hmin {umax*(T/ns)/HMIN:.4f}")
    print(f"wrote {len(rows)} cells under {root}")


if __name__ == "__main__":
    main()
