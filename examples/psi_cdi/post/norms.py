"""Error norms (relative L1 E_r, volume E_v, shape E_s, E_sharp, and the distance error of the circles case), plus
boundedness and contour distances.

Every integral is an area integral: the 3D GLL mass matrix summed and divided by the run's `thickness`
(`post.io.Run`). Denominators are the exact field's integral, as the norms are defined. Saini's own Rider-Kothe code divides
by the area *outside* the disk (his CLS is 1 outside), about 13x ours: compare by rescoring his dumps here.
"""
import numpy as np
from matplotlib.figure import Figure
from numpy.polynomial import legendre as leg
from scipy.spatial import cKDTree


def area_integral(f, run):
    return float((f * run.coef.B).sum()) / run.thickness


def E_r(phi, phi_e, run):
    """Relative L1 error: int |phi - phi_e| / int phi_e."""
    return area_integral(np.abs(phi - phi_e), run) / area_integral(phi_e, run)


def E_v(phi, phi_0, phi_e, run):
    """Volume error, signed: (int phi - int phi_0) / int phi_e."""
    return (area_integral(phi, run) - area_integral(phi_0, run)) / area_integral(phi_e, run)


def heaviside(g):
    return np.where(g >= 0.0, 1.0, 0.0)


def E_s(phi, H_e, run, perimeter):
    """Shape error with a sharp Heaviside at the GLL points: int |H(phi - 1/2) - H_e| / (2 P int H_e).

    `H_e` is the exact indicator on the nodes (`heaviside(phi_e - 0.5)`, or a point-in-polygon test for the
    marker-advected Rider-Kothe interface); `perimeter` is the exact interface length.
    """
    num = area_integral(np.abs(heaviside(phi - 0.5) - H_e), run)
    return num / (2.0 * perimeter * area_integral(H_e, run))


def E_sharp(phi, dist, run, nq=24):
    """Error against the sharp shape: int |phi - H(dist)| / int H(dist), H the indicator of dist > 0, on the mid
    z-layer. Unlike E_r it keeps the width of the profile: a tanh profile on the exact shape scores
    2 ln2 eps perimeter / area. The jump of H lies between the GLL nodes, so phi's element polynomials are integrated
    on nq x nq Gauss points per element."""
    m = run.msh
    iz = m.z.shape[1] // 2
    q, w = leg.leggauss(nq)
    J, dJ = _lagrange(m.x.shape[-1] - 1, q)
    at = lambda f, S, R: np.einsum("ai,eij,bj->eab", S, np.asarray(f[:, iz], dtype=float), R)
    x, y = at(m.x, J, J), at(m.y, J, J)
    det = np.abs(at(m.x, J, dJ) * at(m.y, dJ, J) - at(m.x, dJ, J) * at(m.y, J, dJ))
    W, inside = det * w[:, None] * w, dist(x, y) > 0
    return float((np.abs(at(phi, J, J) - inside) * W).sum() / W[inside].sum())


def E_r_distance(psi, psi_e, run):
    """int |psi - psi_e| / int psi_e (signed denominator): the circles case's distance error."""
    return area_integral(np.abs(psi - psi_e), run) / area_integral(psi_e, run)


def violation(phi):
    """max(-phi, phi - 1, 0) over the nodes."""
    return max(float(-phi.min()), float(phi.max() - 1.0), 0.0)


def zspread(phi):
    """max |phi - phi(z-layer 0)|: the fields should be z-invariant."""
    return float(np.abs(phi - phi[:, :1]).max())


DS = 1e-4      # spacing of the resampled curves
SUB = 4        # contour(): cells per direction for the first guess, per polynomial order


def _resample(paths, ds=DS):
    pts = []
    for v in paths:
        for a, b in zip(v[:-1], v[1:]):
            n = max(1, int(np.ceil(np.hypot(*(b - a)) / ds)))
            pts.append(a + np.outer(np.arange(n) / n, b - a))
        pts.append(v[-1:])
    return np.concatenate(pts) if pts else np.empty((0, 2))


def _pieces(cs):
    """The separate curves of a contour set. Matplotlib returns one path per level, whose subpaths are the
    separate pieces; their vertices joined in one array would add a chord between pieces."""
    return [v for p in cs.get_paths() for v in p.to_polygons(closed_only=False) if len(v) > 1]


def _gll(n):
    return np.concatenate(([-1.0], np.sort(leg.Legendre.basis(n).deriv().roots().real), [1.0]))


def _lagrange(n, r):
    """Values and derivatives at `r` of the n + 1 Lagrange polynomials on the GLL nodes: two (len(r), n + 1) arrays."""
    A = np.linalg.inv(leg.legvander(_gll(n), n))
    return leg.legvander(r, n) @ A, leg.legval(r, leg.legder(A)).T


def contour(run, phi, level=0.5):
    """The `level` contour of phi on the mid z-layer, as points at most about `DS` apart: the zero set of each
    element's own polynomial. Marching squares on `SUB` N cells per direction gives the first guess, Newton steps
    along grad phi in the reference element put every point on the polynomial."""
    m = run.msh
    iz = m.z.shape[1] // 2
    X, Y, P = (np.asarray(a[:, iz], dtype=float) for a in (m.x, m.y, phi))
    n = P.shape[-1] - 1
    lo, hi = P.min((1, 2)), P.max((1, 2))
    near = np.flatnonzero((lo - (hi - lo) <= level) & (level <= hi + (hi - lo)) & (hi > lo))
    g = np.linspace(-1.0, 1.0, SUB * n + 1)
    J = _lagrange(n, g)[0]
    ax = Figure().add_subplot(111)
    rs, el = [], []
    for e in near:
        p = J @ P[e] @ J.T
        if not p.min() < level < p.max():
            continue
        half = 0.5 * max(np.ptp(X[e]), np.ptp(Y[e]))
        q = _resample(_pieces(ax.contour(g, g, p, levels=[level])), DS / half)
        ax.clear()
        rs.append(q)
        el.append(np.full(len(q), e))
    if not rs:
        return np.empty((0, 2))
    rs, el = np.concatenate(rs), np.concatenate(el)
    at = lambda F, S, R: np.einsum("pi,pij,pj->p", S, F[el], R)
    for _ in range(4):
        (R, dR), (S, dS) = _lagrange(n, rs[:, 0]), _lagrange(n, rs[:, 1])
        grad = np.column_stack([at(P, S, dR), at(P, dS, R)])
        newton = lambda g: (level - at(P, S, R))[:, None] * g / np.maximum((g ** 2).sum(1), 1e-300)[:, None]
        step = newton(grad)
        step = newton(np.where(np.abs(rs + step) > 1.0, 0.0, grad))  # at an element edge, along the edge
        rs = np.clip(rs + np.clip(step, g[0] - g[1], g[1] - g[0]), -1.0, 1.0)
    R, S = _lagrange(n, rs[:, 0])[0], _lagrange(n, rs[:, 1])[0]
    return np.column_stack([at(X, S, R), at(Y, S, R)])


def exact_contour(dist, n=2001):
    """The zero contour of an exact distance: marching squares on an n x n grid of [0,1]^2, then one step of the
    distance along its gradient."""
    g = np.linspace(0, 1, n)
    X, Y = np.meshgrid(g, g)
    cs = Figure().add_subplot(111).contour(X, Y, dist(X, Y), levels=[0.0])
    p, h = _resample(_pieces(cs)), 1e-6
    x, y = p.T
    grad = np.column_stack([dist(x + h, y) - dist(x - h, y), dist(x, y + h) - dist(x, y - h)]) / (2 * h)
    return p - dist(x, y)[:, None] * grad


def _segments(p):
    """The segments of a resampled curve. Consecutive points further apart than the resampling are two pieces."""
    s = np.stack([p[:-1], p[1:]], axis=1)
    return s[np.hypot(*(s[:, 1] - s[:, 0]).T) < 1.5 * DS]


def _to_curve(q, s):
    """Distance from each point of `q` to the curve of segments `s`: to the segments whose midpoints are nearest,
    not to the nearest sampled point, which is up to DS/2 along the curve."""
    _, k = cKDTree(s.mean(1)).query(q, k=min(4, len(s)))
    a, b = s[k.reshape(len(q), -1)].transpose(2, 0, 1, 3)
    d = b - a
    w = np.clip(((q[:, None] - a) * d).sum(-1) / np.maximum((d ** 2).sum(-1), 1e-300), 0.0, 1.0)
    return np.hypot(*(a + w[..., None] * d - q[:, None]).transpose(2, 0, 1)).min(1)


def contour_distance(c, e, H):
    """(d_mean, d_max) between two resampled curves, in units of H: the mean of the two one-sided mean distances
    (each weighted by length), and the symmetric Hausdorff distance."""
    sc, se = _segments(c), _segments(e)
    if not len(sc) or not len(se):
        return np.nan, np.nan
    mean, top = [], []
    for s, o in ((sc, se), (se, sc)):
        d = _to_curve(s.mean(1), o)
        mean.append(np.average(d, weights=np.hypot(*(s[:, 1] - s[:, 0]).T)))
        top.append(d.max())
    return float(0.5 * sum(mean) / H), float(max(top) / H)
