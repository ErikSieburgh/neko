"""Error norms (relative L1 E_r, volume E_v, shape E_s, and the distance error of the circles case), plus
boundedness and contour distances.

Every integral is an area integral: the 3D GLL mass matrix summed and divided by the run's `thickness`
(`post.io.Run`). Denominators are the exact field's integral, as the norms are defined. Saini's own Rider-Kothe code divides
by the area *outside* the disk (his CLS is 1 outside), about 13x ours: compare by rescoring his dumps here.
"""
import numpy as np
import matplotlib.tri as mtri
from matplotlib.figure import Figure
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


def E_r_distance(psi, psi_e, run):
    """int |psi - psi_e| / int psi_e (signed denominator): the circles case's distance error."""
    return area_integral(np.abs(psi - psi_e), run) / area_integral(psi_e, run)


def violation(phi):
    """max(-phi, phi - 1, 0) over the nodes."""
    return max(float(-phi.min()), float(phi.max() - 1.0), 0.0)


def zspread(phi):
    """max |phi - phi(z-layer 0)|: the fields should be z-invariant."""
    return float(np.abs(phi - phi[:, :1]).max())


DS = 1e-4


def _resample(paths):
    pts = []
    for v in paths:
        for a, b in zip(v[:-1], v[1:]):
            n = max(1, int(np.ceil(np.hypot(*(b - a)) / DS)))
            pts.append(a + np.outer(np.arange(n) / n, b - a))
        pts.append(v[-1:])
    return np.concatenate(pts)


def _pieces(cs):
    """The separate curves of a contour set. Matplotlib returns one path per level, whose subpaths are the
    separate pieces; their vertices joined in one array would add a chord between pieces."""
    return [v for p in cs.get_paths() for v in p.to_polygons(closed_only=False) if len(v) > 1]


def contour(run, phi, level=0.5):
    """The `level` contour of phi on the mid z-layer, linear on a Delaunay triangulation of the GLL points,
    resampled every `DS`."""
    m = run.msh
    iz = m.z.shape[1] // 2
    xy = np.column_stack([m.x[:, iz].ravel(), m.y[:, iz].ravel()])
    xy, idx = np.unique(np.round(xy, 12), axis=0, return_index=True)
    v = phi[:, iz].ravel()[idx]
    cs = Figure().add_subplot(111).tricontour(mtri.Triangulation(xy[:, 0], xy[:, 1]), v, levels=[level])
    return _resample(_pieces(cs))


def exact_contour(dist, n=2001):
    """The zero contour of an exact distance on an n x n grid of [0,1]^2."""
    g = np.linspace(0, 1, n)
    X, Y = np.meshgrid(g, g)
    cs = Figure().add_subplot(111).contour(X, Y, dist(X, Y), levels=[0.0])
    return _resample(_pieces(cs))


def contour_distance(c, e, H):
    """(d_mean, d_max) between two resampled curves, in units of H: the mean of the two one-sided mean
    distances, and the symmetric Hausdorff distance."""
    dc, _ = cKDTree(e).query(c)
    de, _ = cKDTree(c).query(e)
    return 0.5 * (dc.mean() + de.mean()) / H, max(dc.max(), de.max()) / H
