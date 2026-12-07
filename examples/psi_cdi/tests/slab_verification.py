"""V1, V2 from logs/output_slab_{v1,v2}_n{8,10,12}: max |phi - phi_e| (V1) and E_r (V2) at the last frame, against the
exact slab at the frame's own time. Pass: V1 falls at least 10x per step in N; V2's E_r falls with N."""
import logging
logging.disable(logging.INFO)
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from post import exact, io, norms  # noqa: E402

EPS = 0.01
ok, rows = True, {}
for v, u in (("v1", 0.0), ("v2", 1.0)):
    vals = []
    for n in (8, 10, 12):
        run = io.load_run(f"logs/output_slab_{v}_n{n}")
        t, phi, _ = run.frame(len(run.files) - 1)
        phi_e = exact.phase(exact.slab(t, u)(run.msh.x), EPS)
        m = float(np.abs(phi - phi_e).max()) if v == "v1" else norms.E_r(phi, phi_e, run)
        vals.append(m)
        print(f"{v} N={n} t={t:.6f} {'max|phi-phi_e|' if v == 'v1' else 'E_r'}={m:.4e}")
    rows[v] = vals
p1 = all(a >= 10 * b for a, b in zip(rows["v1"], rows["v1"][1:]))
p2 = all(a > b for a, b in zip(rows["v2"], rows["v2"][1:]))
print(("PASS" if p1 else "FAIL") + " V1 falls >= 10x per step in N: " + " > ".join("%.3e" % x for x in rows["v1"]))
print(("PASS" if p2 else "FAIL") + " V2 E_r falls with N: " + " > ".join("%.3e" % x for x in rows["v2"]))
sys.exit(0 if p1 and p2 else 1)
