"""test_norms.py: the contour scorer against shapes it must get exactly. usage: python3 tests/test_norms.py

  C1  a quadratic phi is its own element polynomial: its 0.5 contour is the circle to round-off
  C2  a circle grown by a known offset scores d_mean = d_max = offset, down to 1e-5 H
  C3  the t = 0 drop's d_mean falls by more than 5x from N = 3 to 7 at equal xi, and does not move when the first guess is refined
  C4  E_sharp of the t = 0 drop is 2 ln2 eps perimeter / area
"""
import os, sys
from types import SimpleNamespace as NS
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from post import exact, norms  # noqa: E402

H, R, X0, Y0 = 1 / 50, 0.25, 0.513, 0.487
circle = lambda grow=0.0: (lambda x, y: R + grow - np.hypot(x - X0, y - Y0))


def grid(n):
    """A one-layer stand-in for post.io.Run: H-sized elements of order n on [0,1]^2."""
    k, g = round(1 / H), (norms._gll(n) + 1) / 2 * H
    one, o = np.ones((k, k, n + 1, n + 1)), np.arange(k) * H
    x, y = one * (o[None, :, None, None] + g), one * (o[:, None, None, None] + g[:, None])
    return NS(msh=NS(**{a: v.reshape(k * k, 1, n + 1, n + 1) for a, v in (("x", x), ("y", y), ("z", 0 * x))}))


ok = True


def check(name, passed, text):
    global ok
    ok &= bool(passed)
    print("PASS" if passed else "FAIL", name, text)


d = {}
for n in (3, 5, 7):
    run = grid(n)
    c = norms.contour(run, 0.5 + 10 * (R ** 2 - (run.msh.x - X0) ** 2 - (run.msh.y - Y0) ** 2))
    err = np.abs(circle()(*c.T)).max() / H
    check("C1", err < 1e-11, f"N={n}: contour off the circle by {err:.1e} H")
    for off in (1e-5, 1e-3, 1e-1):
        m, x = norms.contour_distance(c, norms.exact_contour(circle(off * H)), H)
        check("C2", max(abs(m - off), abs(x - off)) < 1e-6, f"N={n}: offset {off:g} H scores {m:.3e}, {x:.3e}")
    phi, e = exact.phase(exact.drop()(run.msh.x, run.msh.y), 1.4 * H / n), norms.exact_contour(exact.drop())
    d[n] = norms.contour_distance(norms.contour(run, phi), e, H)[0]
    sub, norms.SUB = norms.SUB, 2 * norms.SUB
    fine, norms.SUB = norms.contour_distance(norms.contour(run, phi), e, H)[0], sub
    for xi in (0.7, 1.4, 2.8):
        eps = xi * H / n
        got = norms.E_sharp(exact.phase(exact.drop()(run.msh.x, run.msh.y), eps), exact.drop(), run)
        want = 2 * np.log(2) * eps * exact.DROP_PERIMETER / (np.pi * exact.DROP_R ** 2)
        check("C4", abs(got / want - 1) < 0.005, f"N={n} xi={xi}: E_sharp {got:.4e}, exact {want:.4e}, ratio {got / want:.4f}")
    check("C3", abs(fine / d[n] - 1) < 1e-3, f"N={n}: drop at t = 0, d_mean {d[n]:.3e}, refined {fine:.3e}")
check("C3", d[3] > 5 * d[7], f"d_mean at N = 3 over N = 7: {d[3] / d[7]:.1f}")
sys.exit(not ok)
