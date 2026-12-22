"""surrogate1d.py: Neko's CDI phi step in 1D, to predict the (eps/H, gamma/u_max) map at order N.

usage (N from --N, default 5): surrogate1d.py check                 mass, dt and N = 1 sanity checks
       surrogate1d.py mmatrix               the M-matrix (Z-sign) test of the linearised operator, N = 1 and N = 5
       surrogate1d.py map [-j J]            the 7x7 surrogate map -> surrogate_map_N<N>.npz, .txt (next to this file,
                                            where gen_sweep.py reads it); mmatrix writes ./mmatrix.txt
       surrogate1d.py curve [-j J] [--H 1/K] [--out DIR]
                                            worst against xi = N eps/H, x1.05 apart from 0.4, at the seven gamma/u_max:
                                            the edges, the xi from which worst <= 1e-3, 1e-6 and 1e-12 (log-log
                                            interpolated between the two xi that bracket it), over T and over the
                                            first T_EARLY; xi*, the first xi of the 1e-6 edge's list as it stands
                                            (the fold test's anchor, README)
                                            -> surrogate_curve_N<N>.npz, .txt (H = 1/50; ..._H250 at 1/250), else DIR/..._H<K>.*
       surrogate1d.py fit [--out DIR]       edge = a + b (u_max/gamma)^p over surrogate_curve_N{3,5,7}, p free and
                                            p = 1/2, per edge; the edges' spread over N and, with DIR's curves at
                                            H = 1/25 and 1/100, over H; N = 1 at H = 1/250 -> surrogate_fit.txt.
                                            1e-11 stands beside 1e-12 because round-off can pass 1e-12 above the edge.
                                            gain: N = 1's edge over N's; halfH: the edge at H = 1/100 over 1/50's
       surrogate1d.py settle [-j J]         has the 1e-6 edge settled at T = 1? N = 3 and 5 run to T = 2, N = 1 at
                                            H = 1/250 to T = 2 and 4, and N = 1 at the node counts of N = 3 and 7
                                            (H = 1/150, 1/350), on the curve's xi round the known edge
                                            -> surrogate_settle.txt

The scheme is the one `common/psi_cdi.f90` hands Neko's scalar solver, in 1D:
  - GLL spectral elements, order N, K elements of size H on a periodic [0, 1]; the global mass B is diagonal.
  - advection u dphi/dx, collocated per element, times B, gather-summed (Neko's convective term; u uniform, so the
    dealiasing changes nothing);
  - compression Gamma d/dx(-phi(1-phi) n), the derivative per element (Neko's `div`) times B, gather-summed, as a
    user source;
  - both explicit with EXT3, the diffusion eps*Gamma implicit with BDF3, ramping 1 -> 2 -> 3 as Neko does;
  - n from psi as `unit_normal`: the element derivative of the nodal psi, averaged at shared nodes, divided by
    max(|grad psi|, 1e-6) (GRAD_FLOOR). psi is the exact signed distance of the translated slab (psi's own errors
    are left out).
Problem: a slab phi = (1 + tanh(psi / 2 eps)) / 2 of width 0.5 translated by u = 1 for one domain length (T = 1),
  the 1D analogue of a rigid motion that returns. Gamma = gamma * u, constant. dt fixed for the whole map by the
  compression limit at the largest gamma: Gamma_max dt / h_GLL,min = 0.05 (the limit psi_cdi.f90 enforces).
Measures: worst = max over every step of max(-phi, phi - 1); E1 = sum B |phi - phi_e| / sum B phi_e at T (the 1D
  E_r); dpos = mean |x_0.5 - exact| / H of the two 0.5 crossings (the 1D analogue of a contour error, E_s);
  mass drift.
"""
import sys, os, math, time
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))


def gll(N):
    """GLL nodes, weights and derivative matrix on [-1, 1]."""
    from numpy.polynomial import legendre as L
    PN = L.Legendre.basis(N)
    x = np.concatenate(([-1.0], np.sort(PN.deriv().roots().real), [1.0]))
    w = 2.0 / (N * (N + 1) * PN(x) ** 2)
    P = PN(x)
    D = np.zeros((N + 1, N + 1))
    for i in range(N + 1):
        for j in range(N + 1):
            if i != j:
                D[i, j] = P[i] / P[j] / (x[i] - x[j])
    D[0, 0] = -N * (N + 1) / 4.0
    D[N, N] = N * (N + 1) / 4.0
    return x, w, D


class Mesh:
    def __init__(self, N, K, L=1.0):
        self.N, self.K, self.H = N, K, L / K
        r, w, D = gll(N)
        self.r, self.w, self.D = r, w, D
        self.n = K * N
        self.g = (np.arange(K)[:, None] * N + np.arange(N + 1)[None, :]) % self.n   # local -> global
        self.x = (np.arange(K)[:, None] * self.H + (r[None, :] + 1) * self.H / 2)   # local coords
        self.xg = np.zeros(self.n)
        self.xg[self.g] = self.x
        self.mult = np.bincount(self.g.ravel(), minlength=self.n).astype(float)
        H = self.H
        self.B = np.bincount(self.g.ravel(), weights=np.tile(w * H / 2, K), minlength=self.n)
        rows, cols = np.repeat(self.g, N + 1, axis=1).ravel(), np.tile(self.g, N + 1).ravel()
        Ke = (2 / H) * D.T @ np.diag(w) @ D
        We = np.diag(w) @ D                           # B (2/H) D = W D
        self.Kmat = sp.csr_matrix((np.tile(Ke.ravel(), K), (rows, cols)), shape=(self.n, self.n))
        self.Cdiv = sp.csr_matrix((np.tile(We.ravel(), K), (rows, cols)), shape=(self.n, self.n))
        self.hmin = (r[1] - r[0]) * H / 2

    def ldiff(self, f):
        """element derivative of a global field, averaged at shared nodes (Neko grad + gs ADD / mult)."""
        d = (2 / self.H) * (self.D @ f[self.g].T).T
        return np.bincount(self.g.ravel(), weights=d.ravel(), minlength=self.n) / self.mult


def slab_psi(x, c, a=0.25):
    d = np.abs(((x - c + 0.5) % 1.0) - 0.5)
    return a - d


def run(N, K, xi_h, gamma, dt, T=1.0, u=1.0, floor=1e-6, every=1):
    """xi_h = eps/H. Returns dict of measures."""
    m = Mesh(N, K)
    eps = xi_h * m.H
    G = gamma * u
    phi_of = lambda c: 0.5 * (1 + np.tanh(slab_psi(m.xg, c) / (2 * eps)))
    nsteps = int(round(T / dt))
    bdf = {1: (1.0, [1.0]), 2: (1.5, [2.0, -0.5]), 3: (11 / 6, [3.0, -1.5, 1 / 3])}
    ext = {1: [1.0], 2: [2.0, -1.0], 3: [3.0, -3.0, 1.0]}
    lu = {}
    for k, (b0, _) in bdf.items():
        lu[k] = spla.splu((sp.diags(b0 / dt * m.B) + eps * G * m.Kmat).tocsc())
    phi = phi_of(0.5)
    mass0 = m.B @ phi
    hist_phi, hist_F = [phi.copy()], []
    worst = early = 0.0
    for step in range(nsteps):
        t = step * dt
        gpsi = m.ldiff(slab_psi(m.xg, 0.5 + u * t))
        nrm = gpsi / np.maximum(np.abs(gpsi), floor)
        F = -u * (m.Cdiv @ phi) + G * (m.Cdiv @ (-phi * (1 - phi) * nrm))
        hist_F.insert(0, F)
        hist_F = hist_F[:3]
        k = min(step + 1, 3)
        b0, bj = bdf[k]
        rhs = m.B / dt * sum(b * p for b, p in zip(bj, hist_phi)) + sum(a * f for a, f in zip(ext[k], hist_F))
        phi = lu[k].solve(rhs)
        hist_phi.insert(0, phi)
        hist_phi = hist_phi[:3]
        if step % every == 0 or step == nsteps - 1:
            worst = max(worst, -phi.min(), phi.max() - 1)
            if (step + 1) * dt <= T_EARLY:
                early = worst
        if not np.isfinite(phi).all() or abs(phi).max() > 10:
            return dict(diverged=True, t=t, worst=np.inf, E1=np.nan, dpos=np.nan, mass=np.nan, early=np.inf)
    pe = phi_of(0.5 + u * nsteps * dt)
    E1 = (m.B @ np.abs(phi - pe)) / (m.B @ pe)
    # 0.5 crossings, linear between nodes, on the sorted global grid
    o = np.argsort(m.xg)
    xs, ps = m.xg[o], phi[o] - 0.5
    cr = [xs[i] - ps[i] * (xs[i + 1] - xs[i]) / (ps[i + 1] - ps[i]) for i in range(len(xs) - 1) if ps[i] * ps[i + 1] < 0]
    c = (0.5 + u * nsteps * dt) % 1.0
    ex = np.array([(c - 0.25) % 1.0, (c + 0.25) % 1.0])
    if len(cr) == 2:
        dp = np.mean([np.min(np.abs(((np.array(cr) - e + 0.5) % 1.0) - 0.5)) for e in ex]) / m.H
    else:
        dp = np.nan
    return dict(diverged=False, worst=worst, early=early, E1=E1, dpos=dp, mass=(m.B @ phi - mass0) / mass0, ncross=len(cr))


XI_H = np.round(np.geomspace(0.1, 0.6, 7), 4)     # eps/H; xi = N eps/H
GAM = np.round(np.geomspace(0.03125, 2.0, 7), 5)    # gamma / u_max
N_ = int(sys.argv[sys.argv.index("--N") + 1]) if "--N" in sys.argv else 5
K_ = int(sys.argv[sys.argv.index("--H") + 1].removeprefix("1/")) if "--H" in sys.argv else 50   # Zalesak's H = 1/50
T_EARLY = 0.05 * math.sqrt(2)                      # the drop's edge ladders run this long (gen_sweep.py), at |u| = u here
EDGES = (1e-3, 1e-6, 1e-12)
W_FLOOR = 1e-16                                    # worst below this (or 0) counts as this in the interpolation


def edge(xi, w, bound):
    """The xi from which worst <= bound, log-log interpolated; nan where the xi do not bracket it."""
    bad = np.where(~(w <= bound))[0]
    if not bad.size or bad[-1] == len(xi) - 1:
        return np.nan
    i = bad[-1]
    a, b = np.log(np.clip(w[i:i + 2], W_FLOOR, 1.0))
    return float(xi[i] * (xi[i + 1] / xi[i]) ** ((a - np.log(bound)) / (a - b)))


OUT = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else HERE


def curve_file(N, K=50):
    return os.path.join(OUT if K not in (50, 250) else HERE, f"surrogate_curve_N{N}" + ("" if K == 50 else f"_H{K}"))


def map_dt():
    m = Mesh(N_, K_)
    return 0.05 * m.hmin / GAM.max()


def settle_cell(a):
    N, K, T, j, xi = a
    dt = 0.05 * Mesh(N, K).hmin / GAM.max()
    return a, run(N, K, xi / N, GAM[j], dt, T=float(T), every=10)["worst"]


def cell(args):
    xh, g, dt = args
    t0 = time.time()
    r = run(N_, K_, xh, g, dt, every=10)
    r.update(xi_h=xh, gamma=g, sec=time.time() - t0)
    return r


def main():
    cmd = sys.argv[1] if len(sys.argv) > 1 else "check"
    if cmd == "check":
        dt = map_dt()
        print(f"N={N_} K={K_} hmin={Mesh(N_, K_).hmin:.4e} map dt={dt:.4e}")
        for xh, g in ((0.3, 0.5), (0.1, 2.0)):
            a = run(N_, K_, xh, g, dt)
            b = run(N_, K_, xh, g, dt / 2)
            print(f"eps/H {xh} gamma {g}: dt   E1 {a['E1']:.4e} dpos {a['dpos']:.3e} worst {a['worst']:.2e} mass {a['mass']:.1e}")
            print(f"{'':22}dt/2 E1 {b['E1']:.4e} dpos {b['dpos']:.3e} worst {b['worst']:.2e} mass {b['mass']:.1e}")
    elif cmd == "mmatrix":
        out = []
        for N in (1, 5):
            K = 250 // N
            m = Mesh(N, K)
            off = m.Kmat.copy().tolil()
            off.setdiag(0)
            out.append(f"N={N}: max positive off-diagonal of K (stiffness alone) = {off.toarray().max():.3e}")
            # Z-sign test of L = eps Gamma K + a Cdiv, |a| = u + Gamma (the largest flux velocity), both signs
            ok = np.zeros((len(XI_H), len(GAM)), bool)
            for i, xh in enumerate(XI_H):
                for j, g in enumerate(GAM):
                    eps = (5 * xh) * m.H / N              # the same xi = eps/(H/N) at both N
                    good = True
                    for s in (1, -1):
                        Lm = (eps * g * m.Kmat + s * (1 + g) * m.Cdiv).toarray()
                        np.fill_diagonal(Lm, 0)
                        good &= Lm.max() <= 1e-14
                    ok[i, j] = good
            xi = XI_H * 5
            out.append(f"  Z-matrix region (rows xi = eps/(H/N) {np.round(xi, 3).tolist()}, cols gamma {GAM.tolist()}):")
            for i in range(len(xi)):
                mir = "".join("+" if xi[i] >= 0.5 * (1 / g + 1) else "." for g in GAM)
                out.append(f"    xi {xi[i]:5.3f}  test {''.join('Z' if v else '.' for v in ok[i])}   eps/dx >= (1 + 1/gamma)/2 {mir}")
        txt = "\n".join(out)
        print(txt)
        open("mmatrix.txt", "w").write(txt + "\n")
    elif cmd == "map":
        from multiprocessing import Pool
        J = int(sys.argv[sys.argv.index("-j") + 1]) if "-j" in sys.argv else 8
        dt = map_dt()
        jobs = [(xh, g, dt) for xh in XI_H for g in GAM]
        with Pool(J) as p:
            res = p.map(cell, jobs)
        W = np.array([r["worst"] for r in res]).reshape(7, 7)
        E = np.array([r["E1"] for r in res]).reshape(7, 7)
        P = np.array([r["dpos"] for r in res]).reshape(7, 7)
        M = np.array([r["mass"] for r in res]).reshape(7, 7)
        np.savez(os.path.join(HERE, f"surrogate_map_N{N_}.npz"), N=N_, xi_h=XI_H, gamma=GAM, worst=W, E1=E, dpos=P, mass=M, dt=dt)
        lines = [f"# surrogate1d.py map: N={N_}, H=1/{K_}, T=1, dt={dt:.4e}; rows eps/H, cols gamma/u_max",
                 "# gamma: " + " ".join(f"{g:8.4f}" for g in GAM)]
        for name, A, f in (("worst", W, "{:8.1e}"), ("E1", E, "{:8.2e}"), ("dpos/H", P, "{:8.2e}"), ("mass", M, "{:8.1e}")):
            lines.append(f"## {name}")
            for i, xh in enumerate(XI_H):
                lines.append(f"eps/H {xh:6.4f} " + " ".join(f.format(v) for v in A[i]))
        lines.append(f"# wall: max {max(r['sec'] for r in res):.0f} s per cell")
        txt = "\n".join(lines)
        print(txt)
        open(os.path.join(HERE, f"surrogate_map_N{N_}.txt"), "w").write(txt + "\n")
    elif cmd == "curve":
        from multiprocessing import Pool
        J = int(sys.argv[sys.argv.index("-j") + 1]) if "-j" in sys.argv else 8
        dt = map_dt()
        xi = np.round(0.4 * 1.05 ** np.arange(55 if N_ > 1 else 83), 4)     # 0.4 .. 5.6; N = 1: .. 22
        with Pool(J) as p:
            res = p.map(cell, [(x / N_, g, dt) for x in xi for g in GAM], chunksize=2)
        W, Y = (np.array([r[k] for r in res]).reshape(len(xi), len(GAM)) for k in ("worst", "early"))
        star = []
        for w in W.T:
            bad = np.where(~(w <= 1e-6))[0]
            star.append(xi[bad[-1] + 1] if bad.size and bad[-1] + 1 < len(xi) else (xi[0] if not bad.size else np.nan))
        E, F = (np.array([[edge(xi, w, b) for w in A.T] for b in EDGES]) for A in (W, Y))
        np.savez(curve_file(N_, K_) + ".npz", N=N_, xi=xi, gamma=GAM, worst=W, early=Y, xi_star=star, bounds=EDGES,
                 edge=E, edge_early=F, dt=dt)
        lines = [f"# surrogate1d.py curve: N={N_}, H=1/{K_}, T=1, dt={dt:.4e}; rows xi = N eps/H, cols gamma/u_max",
                 f"h_min/H {Mesh(N_, K_).hmin * K_:.6f}",
                 "# gamma: " + " ".join(f"{g:8.4f}" for g in GAM)]
        lines += [f"xi* gamma {g:6.4f} {s:6.4f}" for g, s in zip(GAM, star)]
        lines += [f"edge {b:.0e} gamma {g:6.4f} {E[i, j]:6.4f} early {F[i, j]:6.4f}"
                  for i, b in enumerate(EDGES) for j, g in enumerate(GAM)]
        lines.append("## worst")
        lines += [f"xi {x:6.4f} " + " ".join(f"{v:8.1e}" for v in W[i]) for i, x in enumerate(xi)]
        txt = "\n".join(lines)
        print(txt)
        open(curve_file(N_, K_) + ".txt", "w").write(txt + "\n")
    elif cmd == "fit":
        from scipy.optimize import least_squares
        load = lambda n, K: np.load(curve_file(n, K) + ".npz")["worst"]
        xi = np.load(curve_file(5) + ".npz")["xi"]
        Hs = [K for K in (25, 50, 100) if all(os.path.exists(curve_file(n, K) + ".npz") for n in (3, 5, 7))]
        C = {(n, K): load(n, K) for n in (3, 5, 7) for K in Hs}
        x = 1 / GAM
        row = lambda v: " ".join(f"{a:.3f}" for a in v)
        lines = ["# surrogate1d.py fit: edge xi = a + b (u_max/gamma)^p, least squares in log xi over N = 3, 5, 7 and the "
                 "seven gamma/u_max; dev = largest factor off", "# gamma: " + " ".join(f"{g:.4f}" for g in GAM)]
        n1 = curve_file(1, 250) + ".npz"
        for b in (1e-3, 1e-6, 1e-11, 1e-12):
            D = {k: np.array([edge(xi, w, b) for w in W.T]) for k, W in C.items()}
            E = np.array([D[(n, 50)] for n in (3, 5, 7)])
            for K in Hs:
                A = np.array([D[(n, K)] for n in (3, 5, 7)])
                lines.append(f"spread {b:.0e} H 1/{K} max/min over N: " + row(A.max(0) / A.min(0)))
            for n in (3, 5, 7):
                A = np.array([D[(n, K)] for K in Hs])
                lines.append(f"overH {b:.0e} N {n} max/min over H: " + row(A.max(0) / A.min(0)))
                if 100 in Hs:
                    lines.append(f"halfH {b:.0e} N {n} 1/100 over 1/50: " + row(D[(n, 100)] / D[(n, 50)]))
            if os.path.exists(n1):
                q = np.load(n1)
                e1 = np.array([edge(q["xi"], w, b) for w in q["worst"].T])
                lines.append(f"N1 {b:.0e} edge: " + row(e1))
                lines.append(f"N1 {b:.0e} edge over (1 + u_max/gamma)/2: " + row(e1 / ((1 + x) / 2)))
                lines += [f"gain {b:.0e} N {n} edge of N = 1 over it: " + row(e1 / D[(n, 50)]) for n in (3, 5, 7)]
            for name, free in (("free", True), ("half", False)):
                f = lambda p: p[0] + p[1] * x ** (p[2] if free else 0.5)
                m = np.isfinite(E)
                s = least_squares(lambda p: (np.log(f(p)) - np.log(E))[m], [0.5, 0.4] + [0.5] * free)
                lines.append(f"fit {b:.0e} {name} a {s.x[0]:.4f} b {s.x[1]:.4f} p {s.x[2] if free else 0.5:.4f} "
                             f"dev {np.exp(np.abs(s.fun).max()):.3f} points {m.sum()}")
        txt = "\n".join(lines)
        print(txt)
        open(os.path.join(HERE, "surrogate_fit.txt"), "w").write(txt + "\n")
    elif cmd == "settle":
        from multiprocessing import Pool
        J = int(sys.argv[sys.argv.index("-j") + 1]) if "-j" in sys.argv else 8
        ref = {(n, K): np.load(curve_file(n, K) + ".npz") for n, K in ((1, 250), (3, 50), (5, 50), (7, 50))}
        e6 = {k: q["edge"][list(q["bounds"]).index(1e-6)] for k, q in ref.items()}
        conf = [(3, 50, 2), (5, 50, 2), (1, 250, 2), (1, 250, 4), (1, 150, 1), (1, 350, 1)]
        jobs = [(n, K, T, j, float(x)) for n, K, T in conf for j in range(len(GAM))
                for x in ref[(1, 250)]["xi"] if 0.93 <= x / e6[(1, 250) if n == 1 else (n, K)][j] <= 1.32]
        jobs.sort(key=lambda a: -(a[0] * a[1]) ** 2 * a[2])
        with Pool(J) as p:
            res = p.map(settle_cell, jobs, chunksize=1)
        row = lambda v: " ".join(f"{a:.3f}" for a in v)
        lines = ["# surrogate1d.py settle: the 1e-6 edge xi; nan: not bracketed by the xi run (0.93 to 1.32 of the T = 1 edge)",
                 "# gamma: " + " ".join(f"{g:.4f}" for g in GAM)]
        lines += [f"N {n} H 1/{K} T 1 (curve): " + row(e) for (n, K), e in e6.items()]
        for c in conf:
            col = [sorted((a[4], w) for a, w in res if a[:4] == (*c, j)) for j in range(len(GAM))]
            lines.append("N {} H 1/{} T {}: ".format(*c) + row([edge(*np.array(r).T, 1e-6) for r in col]))
        txt = "\n".join(lines)
        print(txt)
        open(os.path.join(HERE, "surrogate_settle.txt"), "w").write(txt + "\n")


if __name__ == "__main__":
    main()
