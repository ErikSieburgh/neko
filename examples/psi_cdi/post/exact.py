"""Exact solutions, mirroring the geometry fixed in the cases' Fortran. Distances are positive inside, except
the circles distance, which is negative inside. All flows are on [0,1]^2."""
import numpy as np
from matplotlib.path import Path


def phase(dist, eps):
    """The CDI equilibrium profile of a signed distance."""
    return 0.5 * (1.0 + np.tanh(dist / (2.0 * eps)))


def periodic(dist):
    """The nearest of the nine periodic images of `dist(x, y)`."""
    def f(x, y):
        best = dist(x, y)
        for dx in (-1.0, 0.0, 1.0):
            for dy in (-1.0, 0.0, 1.0):
                cand = dist(x + dx, y + dy)
                best = np.where(np.abs(cand) < np.abs(best), cand, best)
        return best
    return f


# --- advecting_slab_1d: half-width 0.2 at x = 0.5, u = 1, period 1 ---
SLAB_HALFWIDTH, SLAB_CENTER = 0.2, 0.5


def slab(t=0.0, u=1.0):
    def f(x, y=None):
        dx = np.abs((x - (SLAB_CENTER + u * t)) % 1.0)
        return SLAB_HALFWIDTH - np.minimum(dx, 1.0 - dx)
    return f


# --- zalesak_disk: the slotted disk, rigid rotation at omega = pi about (0.5, 0.5), period 2 ---
CX, CY, R = 0.5, 0.75, 0.15
SLOT_HALFWIDTH, SLOT_TOP = 0.025, 0.85
ZALESAK_PERIMETER = (2 * np.pi * R - 2 * R * np.arcsin(SLOT_HALFWIDTH / R)
                     + 2 * (SLOT_TOP - (CY - np.sqrt(R ** 2 - SLOT_HALFWIDTH ** 2))) + 2 * SLOT_HALFWIDTH)


def slotted_disk(x, y):
    d0 = np.sqrt((x - CX) ** 2 + (y - CY) ** 2) - R
    d1 = SLOT_HALFWIDTH - np.abs(x - CX)
    d2 = SLOT_TOP - y
    return -np.maximum(d0, np.minimum(d1, d2))


def rotate_back(x, y, theta, cx=0.5, cy=0.5):
    """The pre-image of (x, y) under a counter-clockwise rotation by theta about (cx, cy)."""
    c, s = np.cos(theta), np.sin(theta)
    xr, yr = x - cx, y - cy
    return cx + c * xr + s * yr, cy - s * xr + c * yr


def zalesak(t=0.0):
    return lambda x, y: slotted_disk(*rotate_back(x, y, np.pi * t))


# --- advecting_drop: radius 0.25 at (0.5, 0.5), u = v = 1/sqrt 2, period sqrt 2 ---
DROP_R = 0.25
DROP_PERIMETER = 2 * np.pi * DROP_R


def drop(t=0.0):
    s = t / np.sqrt(2.0)
    base = lambda x, y: DROP_R - np.sqrt((x - 0.5) ** 2 + (y - 0.5) ** 2)
    per = periodic(base)
    return lambda x, y: per(((x - s) % 1.0), ((y - s) % 1.0))


# --- rider_kothe: the plain disk, u = sin^2(pi x) sin(2 pi y) cos(pi t/T), period T = 8 ---
RK_T = 8.0
DISK_PERIMETER = 2 * np.pi * R


def disk(x, y):
    return R - np.sqrt((x - CX) ** 2 + (y - CY) ** 2)


def _rk_vel(p, t):
    x, y = p[:, 0], p[:, 1]
    f = np.cos(np.pi * t / RK_T)
    return np.c_[np.sin(np.pi * x) ** 2 * np.sin(2 * np.pi * y) * f,
                 -np.sin(2 * np.pi * x) * np.sin(np.pi * y) ** 2 * f]


_RK = {}


def rk_interface(t, dt=1e-3, hmax=2e-4):
    """The exact Rider-Kothe interface at t: 4000 markers on the initial circle, RK4 in time, a marker inserted
    (cubic interpolation along the curve) wherever a gap exceeds hmax. Uses x(t) = x(T - t) for t > T/2, so a
    frame written just past T is measured against its own time."""
    t = max(0.0, RK_T - t) if t > RK_T / 2 else t
    if "p" not in _RK or t < _RK["t"] - 1e-12:
        th = np.linspace(0, 2 * np.pi, 4000, endpoint=False)
        _RK.update(p=np.c_[CX + R * np.cos(th), CY + R * np.sin(th)], t=0.0)
    p, tc = _RK["p"], _RK["t"]
    while tc < t - 1e-12:
        h = min(dt, t - tc)
        k1 = _rk_vel(p, tc)
        k2 = _rk_vel(p + h / 2 * k1, tc + h / 2)
        k3 = _rk_vel(p + h / 2 * k2, tc + h / 2)
        k4 = _rk_vel(p + h * k3, tc + h)
        p = p + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
        tc += h
        seg = np.linalg.norm(np.roll(p, -1, 0) - p, axis=1)
        if (seg > hmax).any():
            pm1, p1, p2 = np.roll(p, 1, 0), np.roll(p, -1, 0), np.roll(p, -2, 0)
            mid = (-pm1 + 9 * p + 9 * p1 - p2) / 16
            w = np.nonzero(seg > hmax)[0]
            p = np.insert(p, w + 1, mid[w], axis=0)
    _RK.update(p=p, t=tc)
    return p


def inside(poly, x, y):
    """1 at nodes inside the closed polygon, else 0; and the polygon's length."""
    closed = np.vstack([poly, poly[:1]])
    pts = np.c_[np.ravel(x), np.ravel(y)]
    h = Path(closed).contains_points(pts).astype(float).reshape(np.shape(x))
    return h, float(np.hypot(*np.diff(closed, axis=0).T).sum())


# --- redistance_circles: two circles, r = 1, a = 0.7 on [-2,2]^2, negative inside ---
CIRC_R, CIRC_A = 1.0, 0.7


def circles(x, y):
    d1 = np.sqrt((x - CIRC_A) ** 2 + y ** 2)
    d2 = np.sqrt((x + CIRC_A) ** 2 + y ** 2)
    hc = np.sqrt(CIRC_R ** 2 - CIRC_A ** 2)
    corner = ((CIRC_A - x) >= (CIRC_A / CIRC_R) * d1) & ((CIRC_A + x) >= (CIRC_A / CIRC_R) * d2)
    return np.where(corner, -np.minimum(np.sqrt(x ** 2 + (y - hc) ** 2), np.sqrt(x ** 2 + (y + hc) ** 2)),
                    np.minimum(d1, d2) - CIRC_R)
