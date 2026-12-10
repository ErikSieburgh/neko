"""Scores of one run: E_r, E_s, E_v at a frame against the exact shape at that frame's own time, the worst
boundedness violation over all frames, and z-spread. Circles: E_r of psi (distance form) at the last frame.

`score(outdir, case_file, kind=None)`: `kind` from the case name's prefix unless given (circles, slab, zalesak, drop, rk); epsilon and
end_time from the .case. `atT` is the frame nearest end_time (v1.1.0 can write one step past it), `last` the last
frame. RK: E_r and E_v against the disk, E_s against the marker-advected interface.
"""
import json
import os

import numpy as np

from . import exact, io, norms


def _at(run, i, kind, eps, phi0):
    t, phi, _ = run.frame(i)
    m = run.msh
    if kind == "slab":
        phi_e = exact.phase(exact.slab(t)(m.x), eps)
        per, H_e = 2.0 * float(m.y.max() - m.y.min()), norms.heaviside(phi_e - 0.5)
    elif kind == "zalesak":
        phi_e = exact.phase(exact.zalesak(t)(m.x, m.y), eps)
        per, H_e = exact.ZALESAK_PERIMETER, norms.heaviside(phi_e - 0.5)
    elif kind == "drop":
        phi_e = exact.phase(exact.drop(t)(m.x, m.y), eps)
        per, H_e = exact.DROP_PERIMETER, norms.heaviside(phi_e - 0.5)
    else:
        phi_e = exact.phase(exact.disk(m.x, m.y), eps)
        H_e, per = exact.inside(exact.rk_interface(t), m.x, m.y)
    return dict(frame=i, t=t, E_r=norms.E_r(phi, phi_e, run), E_s=norms.E_s(phi, H_e, run, per),
                E_v=norms.E_v(phi, phi0, phi_e, run), zspread=norms.zspread(phi))


KINDS = ("circles", "slab", "zalesak", "drop", "rk")


def score(outdir, case_file, kind=None):
    """The metrics of the run in `outdir` (MANIFEST required), configured by `case_file`. `kind` defaults to the
    case file name's prefix; pass it when the file is named otherwise (e.g. run.case)."""
    name = os.path.splitext(os.path.basename(case_file))[0]
    kind = kind or name.split("_")[0]
    if kind not in KINDS:
        raise ValueError(f"unknown case kind {kind!r} (from {case_file}); pass kind= one of {KINDS}")
    cfg = json.load(open(case_file))["case"]
    run = io.load_run(outdir)
    n = len(run.files)
    r = dict(name=name, nframes=n)
    if kind == "circles":
        t, psi, _ = run.frame(n - 1)
        r.update(E_r_distance=norms.E_r_distance(psi, exact.circles(run.msh.x, run.msh.y), run))
        return r
    eps, T = cfg["cdi"]["epsilon"], cfg["time"]["end_time"]
    _, phi0, _ = run.frame(0)
    times, worst = [], 0.0
    for i in range(n):
        t, phi, _ = run.frame(i)
        times.append(t)
        worst = max(worst, norms.violation(phi))
    iT = int(np.argmin(np.abs(np.array(times) - T)))
    r.update(worst=worst, last=_at(run, n - 1, kind, eps, phi0), atT=_at(run, iT, kind, eps, phi0))
    return r
