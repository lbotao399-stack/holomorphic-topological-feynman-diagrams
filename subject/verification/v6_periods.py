"""s08_periods: Proposition dimension shift (eq:shift) numerically and combinatorially; wheel value I_2(W_3;1)=6 zeta(3).
Methods: own Kirchhoff polynomials (spanning-tree enumeration); projective integrals by numpy DE in log
coordinates and mpmath (2D). Wheel: (a) direct 5D DE quadrature; (b) two edges integrated in closed form by
elementary calculus (int dt/(at+b)^2 = 1/(ab), int dt/((a1 t+b1)(a2 t+b2)) = log(a1 b2/(a2 b1))/(a1 b2-a2 b1)),
remaining 3D by DE quadrature. Inclusion P_q in P_{q+1}: exhaustive check of the convergence inequalities of eq:Pq."""
import itertools
import math
import random
import sys
import time

import mpmath as mp
import numpy as np

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vlib as L
import vperiod as VP

rng = random.Random(808)
ONLY = [a[5:] for a in sys.argv[1:] if a.startswith("only=")]
T0 = time.time()


def log(*a):
    print(*a, flush=True)


GRAPHS = {
    "theta": L.Graph(2, [(0, 1), (0, 1), (0, 1)]),
    "C4": L.Graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)]),
    "K4-e": L.Graph(4, [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3)]),
    "K4": L.Graph(4, [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
    "prism": L.Graph(6, [(0, 1), (1, 2), (2, 0), (3, 4), (4, 5), (5, 3), (0, 3), (1, 4), (2, 5)]),
    "K33": L.Graph(6, [(a, b) for a in range(3) for b in range(3, 6)]),
    "K5": L.Graph(5, [(a, b) for a in range(5) for b in range(a + 1, 5)]),
}


def shift_numeric():
    log("== Proposition dimension shift: I_q(G;alpha) = sum_T I_{q+1}(G; alpha + 1_{E minus T})")
    cases = [("theta", 1.6, None), ("theta", 3.0, [2, 2, 2]), ("theta", 2.3, None),
             ("C4", 2.3, None), ("C4", 3.0, [1, 1, 0.5, 0.5]), ("K4-e", 2.2, None), ("K4-e", 3.0, [1, 1, 2, 1, 1])]
    for name, q, al in cases:
        G = GRAPHS[name]
        N = G.N
        mon = G.kirchhoff_monomials()
        trees = G.spanning_trees()
        if al is None:
            best = None
            for _ in range(4000):
                raw = [rng.uniform(0.3, 1.0) for _ in range(N)]
                a1 = [x * q * G.n / sum(raw) for x in raw]
                m = VP.convergence_margin(G.edges, G.nv, a1, q)
                if best is None or m > best[0]:
                    best = (m, a1)
                if m > 0.45:
                    break
            al = best[1]
        if ONLY and f"{name}|{q}" not in ONLY and name not in ONLY:
            continue
        mar = VP.convergence_margin(G.edges, G.nv, al, q)
        vmax = math.asinh(2 / math.pi * 38 / mar)
        h = {3: 0.05, 4: 0.045}.get(N, 0.075)
        t1 = time.time()
        # different step sizes (h, 1.2h) and offsets for the two sides (a common grid satisfies the identity pointwise)
        lhs = VP.dexp(N, al, [(mon, q)], h=h, vmax=vmax, shift=0.37)
        hr = 1.2 * h
        rhs = 0.0
        terms = []
        minmar = math.inf
        for T in trees:
            a2 = [al[e] + (0 if e in T else 1) for e in range(N)]
            minmar = min(minmar, VP.convergence_margin(G.edges, G.nv, a2, q + 1))
            v = VP.dexp(N, a2, [(mon, q + 1)], h=hr, vmax=vmax, shift=0.71)
            terms.append(v)
            rhs += v
        extra = ""
        if N == 3 and q == 1.6:
            lm = VP.mpq(N, al, [(mon, q)], dps=18)
            rm = sum(VP.mpq(N, [al[e] + (0 if e in T else 1) for e in range(N)], [(mon, q + 1)], dps=18) for T in trees)
            extra = f"; mpmath LHS {mp.nstr(lm, 14)} RHS {mp.nstr(rm, 14)}"
        if name == "C4":
            exact = math.prod(math.gamma(a) for a in al) / math.gamma(q)
            extra += f"; closed form prod Gamma(alpha)/Gamma(q) = {exact:.12g}"
        log(f"{name} q={q} alpha={[round(a, 4) for a in al]} (margin {mar:.2f}; shifted margins >= {minmar:.2f}; vmax {vmax:.2f}), "
            f"{len(trees)} trees: LHS {lhs:.12g}, RHS {rhs:.12g}, rel {abs(lhs/rhs-1):.1e} (h {h}/{hr:.3f}){extra}; {time.time()-t1:.1f}s")


def shift_inclusion():
    log("== P_q(G) in P_{q+1}(G): every integer alpha admissible in eq:Pq at q gives admissible alpha+1_{E-T} at q+1")
    for name in ("theta", "C4", "K4-e", "K4", "prism", "K33", "K5"):
        G = GRAPHS[name]
        N, h = G.N, G.n
        subs = [S for k in range(1, N) for S in itertools.combinations(range(N), k)]
        Smat = np.zeros((len(subs), N), dtype=np.int64)
        for i, S in enumerate(subs):
            Smat[i, list(S)] = 1
        hvec = np.array([VP.h_of(G.edges, G.nv, S) for S in subs], dtype=np.int64)
        trees = G.spanning_trees()
        for q in (2, 3, 4):
            if q * h < N:
                continue
            comps = []
            for cut in itertools.combinations(range(1, q * h), N - 1):
                comps.append([b - a for a, b in zip((0,) + cut, cut + (q * h,))])
                if len(comps) > 3_000_000:
                    break
            Al = np.array(comps, dtype=np.int64)
            nal = nbad = 0
            for start in range(0, len(Al), 20000):
                blk = Al[start:start + 20000]
                sums = blk @ Smat.T
                ok = np.all(sums > q * hvec[None, :], axis=1)
                adm = sums[ok]
                nal += int(ok.sum())
                for T in trees:
                    one = np.array([0 if e in T else 1 for e in range(N)], dtype=np.int64)
                    nbad += int(np.sum(~np.all(adm + (Smat @ one)[None, :] > (q + 1) * hvec[None, :], axis=1)))
            log(f"{name} (|E|={N}, h={h}, {len(trees)} trees) q={q}: compositions {len(Al)}, admissible alpha {nal}, "
                f"shifted vectors failing at q+1: {nbad}")


def wheel():
    log("== Wheel W_3 = K_4: I_2(W_3; 1) = binom(4,2) zeta(3) = 6 zeta(3)")
    G = GRAPHS["K4"]
    mon = G.kirchhoff_monomials()
    target = 6 * mp.zeta(3)
    log(f"K4: {len(mon)} spanning trees; 6 zeta(3) = {mp.nstr(target, 16)}")
    # (b) integrate edges a=0 and b=1 analytically, chart t_5 = 1, numeric over t_2, t_3, t_4
    a, b = 0, 1
    P = [tuple(e for e in m if e != a) for m in mon if a in m]          # dU/dt_a = U_{G minus a}
    Q = [m for m in mon if a not in m]                                   # U|_{t_a=0} = U_{G/a}
    P1 = [tuple(e for e in m if e != b) for m in P if b in m]
    P0 = [m for m in P if b not in m]
    Q1 = [tuple(e for e in m if e != b) for m in Q if b in m]
    Q0 = [m for m in Q if b not in m]
    rest = [2, 3, 4]

    def logpoly(mons, S):
        A = VP.comp_matrix(mons, 6)
        Lm = S @ A.T
        mx = Lm.max(axis=1)
        return mx + np.log(np.exp(Lm - mx[:, None]).sum(axis=1))

    def integrand(X):
        S = np.zeros((X.shape[0], 6))
        S[:, rest] = X
        lx = logpoly(P1, S) + logpoly(Q0, S)
        ly = logpoly(Q1, S) + logpoly(P0, S)
        d = lx - ly
        with np.errstate(invalid='ignore', divide='ignore'):
            ratio = np.where(np.abs(d) < 1e-12, 1.0, d / np.expm1(d))
        return np.exp(-ly) * ratio * np.exp(X.sum(axis=1))      # (log x - log y)/(x - y) * Jacobian of t = e^s

    for hh in (0.08, 0.05):
        v = np.arange(-4.2, 4.2 + hh / 2, hh)
        s = np.pi / 2 * np.sinh(v)
        w = hh * np.pi / 2 * np.cosh(v)
        import vnum as VN
        val = VN.product_sum(integrand, [s] * 3, [w] * 3)
        log(f"(b) 2 analytic + 3D DE (h={hh}): {val:.14f}; diff to 6 zeta(3): {val - float(target):+.2e}")
    # (a) direct 5D DE
    for hh in (0.3, 0.22):
        t1 = time.time()
        val = VP.dexp(6, [1] * 6, [(mon, 2)], h=hh, vmax=4.0, chunk=400000)
        log(f"(a) direct 5D DE (h={hh}): {val:.10f}; diff {val - float(target):+.2e}; {time.time()-t1:.0f}s")


if __name__ == "__main__":
    which = [a for a in sys.argv[1:] if not a.startswith("only=")] or ["shift", "inclusion", "wheel"]
    if "wheel" in which:
        wheel()
    if "inclusion" in which:
        shift_inclusion()
    if "shift" in which:
        shift_numeric()
    log(f"total {time.time()-T0:.1f}s")
