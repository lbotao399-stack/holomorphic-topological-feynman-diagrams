r"""Direct-integration controls of the kernel representation, (H,T) with H+T <= 6, T <= 2.

Feynman integral (posspace.py): vertex positions integrated against the heat-kernel propagator forms,
fiber integral computed by sequential Gaussian elimination + edge-space Isserlis + incidence minors
(no cycle matrix, no rho_n, no Pf(A)); then the Schwinger integral:
  T=0 : polygon(H+1), exact Grundmann-Moeller cubature on the simplex (rational nodes), two degrees;
  T=1 : theta(1,D,D), Gauss-Legendre (s,phi) x Gauss-Jacobi (stick-breaking) on the chain chart
        t_{P,j} = x_{P,j}/w_P,  w_A = s^2, w_B = (1-s^2) sin^2 phi, w_C = (1-s^2) cos^2 phi;
  T=2 : polygon(D+1) at Fourier momenta kappa, heat boundary min t = eps, t <= L,
        Gauss-Legendre in log t on every face; eps -> 0 sequence.
Comparison: K_pos = varsigma_ext * K_htk,
  varsigma_ext = (-1)^{C(N,2)C(D,2) + nD + (|V|-1) n C(D,2)}   (code/htk/CONVENTIONS.md section 4).

usage: python3 controls.py [H,T ...]      default: the pairs without an existing control
       python3 controls.py --interval H,sub ...   htk interval of the T=2 control at subdivision sub
"""
import json
import os
import sys
import time
import random
from fractions import Fraction as Fr
from itertools import product
from math import comb, factorial, log, pi

import numpy as np
from scipy.special import roots_jacobi

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from posspace import BulkFloat, bulk_density_exact, QI  # noqa: E402

ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "code"))
import htk  # noqa: E402
from htk.bulk_momentum import FourierBulkKernel, ultraviolet_kernel  # noqa: E402

MISSING = [(1, 0), (5, 0), (6, 0), (0, 1), (3, 1), (4, 1), (5, 1), (0, 2), (1, 2), (2, 2), (3, 2), (4, 2)]


def sext(N, D, n, nv):
    s = comb(N, 2) * comb(D, 2) + n * D + (nv - 1) * n * comb(D, 2)
    return -1 if s & 1 else 1


def digits(a, b):
    if a == b:
        return float("inf")
    return -np.log10(abs(a - b) / abs(b))


def rand_rows(rng, rows, cols):
    return [[Fr(rng.choice([-1, 1]) * rng.randint(1, 5), rng.randint(1, 3)) for _ in range(cols)] for _ in range(rows)]


# ------------------------------------------------------------------ Grundmann-Moeller
def compositions(total, parts):
    if parts == 1:
        yield (total,)
        return
    for k in range(total + 1):
        for rest in compositions(total - k, parts - 1):
            yield (k,) + rest


def gm_rule(n, s):
    """Grundmann-Moeller rule of degree 2s+1 on {x_0..x_{n-1} >= 0, sum <= 1}; barycentric nodes."""
    d = 2 * s + 1
    out = []
    for i in range(s + 1):
        w = Fr((-1) ** i * (d + n - 2 * i) ** d, 2 ** (2 * s) * factorial(i) * factorial(d + n - i))
        for beta in compositions(s - i, n + 1):
            out.append((w, [Fr(2 * b + 1, d + n - 2 * i) for b in beta]))
    return out


def gm_selftest():
    for n in (2, 4, 6):
        for s in (1, 2, 3):
            rule = gm_rule(n, s)
            for a in [(0,) * (n + 1), (1,) + (0,) * n, (2, 1) + (0,) * (n - 1), (0,) * n + (2 * s + 1,)]:
                if sum(a) > 2 * s + 1:
                    continue
                exact = Fr(np.prod([factorial(x) for x in a]), factorial(n + sum(a)))
                approx = sum(w * np.prod([x[j] ** a[j] for j in range(n + 1)]) for w, x in rule)
                assert approx == exact, (n, s, a)
    return True


# ------------------------------------------------------------------ T = 0
def control_T0(H, rng):
    G = htk.polygon(H + 1)
    nv, E = G.nv, G.edges
    N, n, D = len(E), 1, H
    lam = rand_rows(rng, nv - 1, H)
    t0 = time.time()
    vals = []
    s0 = max(1, (H - 1 + 1) // 2)       # degree 2 s0 + 1 >= H - 1 = degree of D_pos on the simplex
    for s in (s0, s0 + 1):
        K = Fr(0)
        rule = gm_rule(N - 1, s)
        for w, x in rule:
            c, U, p, ex = bulk_density_exact(nv, E, x, H, 0, lam)
            assert not c.im and ex == 0 and U == 1
            K += w * c.re
        vals.append((s, len(rule), K))
    tpos = time.time() - t0
    t1 = time.time()
    Kh = htk.kernel_exact(G, lam, T=0)
    th = time.time() - t1
    sg = sext(N, D, n, nv)
    ok = all(v[2] == sg * Kh for v in vals)
    return dict(H=H, T=0, graph="polygon(%d)" % (H + 1), N=N, n=n, nv=nv, sources=str(lam),
                method="position-space fiber integral, exact GM cubature degree %s on the %d-simplex (%s nodes)"
                       % ([2 * v[0] + 1 for v in vals], N - 1, [v[1] for v in vals]),
                value_pos=str(vals[-1][2]), value_htk=str(Kh), sign=sg,
                agreement="exact (rational equality)" if ok else "FAIL", ok=ok,
                time_pos=round(tpos, 2), time_htk=round(th, 2))


# ------------------------------------------------------------------ T = 1
def gl01(m):
    x, w = np.polynomial.legendre.leggauss(m)
    return (x + 1) / 2, w / 2


def gj01(m, alpha):
    x, w = roots_jacobi(m, alpha, 0)
    return (1 + x) / 2, w / 2 ** (alpha + 1)


def stick_nodes(k, m):
    """Nodes x in Delta^{k-1} (k coordinates) and weights for Lebesgue measure on (x_1..x_{k-1})."""
    if k == 1:
        return np.ones((1, 1)), np.ones(1)
    rules = [gj01(m, k - 1 - j) for j in range(1, k)]
    pts, wts = [], []
    for idx in product(range(m), repeat=k - 1):
        u = [rules[j][0][idx[j]] for j in range(k - 1)]
        w = np.prod([rules[j][1][idx[j]] for j in range(k - 1)])
        x, rem = [], 1.0
        for uj in u:
            x.append(rem * uj)
            rem *= (1 - uj)
        x.append(rem)
        pts.append(x)
        wts.append(w)
    return np.array(pts), np.array(wts)


def theta_K(bf, paths, ms, mphi, mx):
    sn, sw = gl01(ms)
    pn, pw = gl01(mphi)
    pn, pw = pn * (pi / 2), pw * (pi / 2)
    xs = [stick_nodes(len(p), mx) for p in paths]
    N = sum(len(p) for p in paths)
    total = 0.0
    tlist, wlist = [], []
    for i, s in enumerate(sn):
        for j, ph in enumerate(pn):
            wA = s * s
            wB = (1 - s * s) * np.sin(ph) ** 2
            wC = (1 - s * s) * np.cos(ph) ** 2
            w = (wA, wB, wC)
            jac = sw[i] * pw[j] * 2 * s * (1 - s * s) * 2 * np.sin(ph) * np.cos(ph)
            jac *= np.prod([w[P] ** (-len(paths[P]) - 1) for P in range(3)])
            for combo in product(*[range(len(x[1])) for x in xs]):
                t = np.empty(N)
                wx = 1.0
                for P in range(3):
                    xp = xs[P][0][combo[P]]
                    wx *= xs[P][1][combo[P]]
                    for k, e in enumerate(paths[P]):
                        t[e] = xp[k] / w[P]
                tlist.append(t)
                wlist.append(jac * wx)
                if len(tlist) >= 200000:
                    total += np.dot(np.array(wlist), bf.density(np.array(tlist)))
                    tlist, wlist = [], []
    if tlist:
        total += np.dot(np.array(wlist), bf.density(np.array(tlist)))
    return total


def control_T1(H, rng, grids):
    D = H + 1
    G, interior = htk.theta(1, D, D)
    nv, E = G.nv, G.edges
    N = len(E)
    n = N - nv + 1
    paths = [[0], list(range(1, 1 + D)), list(range(1 + D, 1 + 2 * D))]
    lam = rand_rows(rng, nv - 1, H) if H else None
    bf = BulkFloat(nv, E, H, 1, lam)
    phase = (-1) ** ((n * 1 // 2) % 2)            # i^{nT} = i^2 = -1 at n = 2
    t1 = time.time()
    Kh = htk.kernel_exact(G, lam, T=1)
    th = time.time() - t1
    Khf = sum(float(q) * pi ** k for k, q in Kh.c.items())
    sg = sext(N, D, n, nv)
    rows = []
    for (ms, mphi, mx) in grids:
        t0 = time.time()
        K = phase * theta_K(bf, paths, ms, mphi, mx)
        rows.append(dict(grid=(ms, mphi, mx), value=K, digits=float(digits(K, sg * Khf)), time=round(time.time() - t0, 2)))
    best = rows[-1]
    return dict(H=H, T=1, graph="theta(1,%d,%d)" % (D, D), N=N, n=n, nv=nv, sources=str(lam),
                method="position-space fiber integral (float), GL(s,phi) x GJ stick-breaking, grids %s"
                       % [r["grid"] for r in rows],
                value_pos=repr(rows[-1]["value"]), value_htk="%s = %.16g" % (Kh, Khf), sign=sg,
                agreement="%.1f digits (finest grid %s)" % (best["digits"], best["grid"]),
                ok=best["digits"] > 10, convergence=rows, time_htk=round(th, 2))


# ------------------------------------------------------------------ T = 2
def poly_eval(p, t):
    out = np.zeros(t.shape[0])
    for exps, c in p.terms():
        term = float(Fr(int(c.p), int(c.q))) * np.ones(t.shape[0])
        for j, a in enumerate(exps):
            if a:
                term = term * t[:, j] ** int(a)
        out += term
    return out


def htk_T2_density(FK, t):
    poly, power = FK.inserted(())
    U = poly_eval(FK.U, t)
    En = poly_eval(FK.energy_numerator, t)
    return poly_eval(poly, t) * np.exp(-En / U) / U ** float(power)


def boundary_nodes(N, eps, L, m):
    x, w = np.polynomial.legendre.leggauss(m)
    a, b = log(eps), log(L)
    s = (b - a) / 2 * x + (a + b) / 2
    ws = (b - a) / 2 * w * np.exp(s)          # dt = t ds
    grid = np.array(list(product(range(m), repeat=N - 1)))
    T = np.exp(s[grid])
    W = np.prod(ws[grid], axis=1)
    return T, W


def heat_boundary(dens, N, eps, L, m):
    T, W = boundary_nodes(N, eps, L, m)
    total = 0.0
    for e in range(N):
        t = np.insert(T, e, eps, axis=1)
        total += eps * np.dot(W, dens(t))
    return total


def control_T2(H, rng, eps, L, ms, eps_seq, mseq, subdiv):
    D = H + 2
    G = htk.polygon(D + 1)
    nv, E = G.nv, G.edges
    N, n = len(E), 1
    lam = rand_rows(rng, nv - 1, H) if H else None
    kap = [[Fr(rng.choice([-1, 1]) * rng.randint(1, 3), 8) for _ in range(2)] for _ in range(nv - 1)]
    bf = BulkFloat(nv, E, H, 2, lam, kap)
    sg = sext(N, D, n, nv)
    t1 = time.time()
    FK = FourierBulkKernel(G, lam, kap, H=H, T=2)
    lo, hi = FK.interval(eps, L, subdivisions=subdiv, bits=40, max_cells=10 ** 6)
    th = time.time() - t1
    uv = ultraviolet_kernel(G, lam, kap, H=H, T=2)
    rows = []
    for m in ms:
        t0 = time.time()
        Kp = heat_boundary(lambda t: bf.density(t), N, eps, L, m)
        Kh = heat_boundary(lambda t: htk_T2_density(FK, t), N, eps, L, m)
        rows.append(dict(m=m, value_pos=Kp, value_htk_GL=Kh, digits=float(digits(Kp, sg * Kh)), time=round(time.time() - t0, 2)))
    Kbest = rows[-1]["value_pos"]
    inside = (sg * float(lo) <= Kbest <= sg * float(hi)) if sg > 0 else (-float(hi) <= Kbest <= -float(lo))
    conv = float(digits(rows[-2]["value_pos"], rows[-1]["value_pos"])) if len(rows) > 1 else None
    seq = []
    for e2 in eps_seq:
        t0 = time.time()
        vals = [heat_boundary(lambda t: bf.density(t), N, e2, L, mm) for mm in mseq]
        seq.append(dict(eps=str(e2), values=vals, time=round(time.time() - t0, 2)))
    return dict(H=H, T=2, graph="polygon(%d)" % (D + 1), N=N, n=n, nv=nv, sources=str(lam), momenta=str(kap),
                cutoffs=(str(eps), str(L)),
                method="position-space fiber integral (float) at Fourier momenta, heat boundary, GL in log t, m=%s" % list(ms),
                value_pos=repr(Kbest), value_htk_GL=repr(rows[-1]["value_htk_GL"]),
                htk_interval=(str(lo), str(hi)), htk_interval_float=(float(lo), float(hi)), subdivisions=subdiv,
                in_htk_interval=bool(inside), sign=sg, gl_convergence_digits=conv,
                agreement="%.1f digits (pointwise identity, same nodes); GL m=%d vs %d: %.1f digits"
                          % (rows[-1]["digits"], rows[-2]["m"], rows[-1]["m"], conv),
                ok=rows[-1]["digits"] > 10 and inside, convergence=rows, uv_limit_htk=str(uv.coefficients) + " (" + uv.route + ")",
                eps_to_0=seq, phase="real coefficient of i^{nT} = i^2", time_htk=round(th, 2))


def tight_intervals(specs):
    """htk interval for the T=2 controls (same graph, sources, momenta, cutoffs) at finer subdivision."""
    out = []
    for H, sub in specs:
        rng = random.Random(1000 * H + 27)
        G = htk.polygon(H + 3)
        lam = rand_rows(rng, G.nv - 1, H) if H else None
        kap = [[Fr(rng.choice([-1, 1]) * rng.randint(1, 3), 8) for _ in range(2)] for _ in range(G.nv - 1)]
        t0 = time.time()
        lo, hi = FourierBulkKernel(G, lam, kap, H=H, T=2).interval(Fr(1, 4), Fr(1), subdivisions=sub, bits=40,
                                                                   max_cells=10 ** 6)
        r = dict(H=H, T=2, subdivisions=sub, momenta=str(kap), htk_interval=(str(lo), str(hi)),
                 htk_interval_float=(float(lo), float(hi)), time=round(time.time() - t0, 2))
        print(json.dumps(r), flush=True)
        out.append(r)
    return out


def main(argv):
    if len(argv) > 1 and argv[1] == "--interval":
        return tight_intervals([tuple(map(int, a.split(","))) for a in argv[2:]])
    pairs = [tuple(map(int, a.split(","))) for a in argv[1:]] or MISSING
    rng = random.Random(20261214)
    assert gm_selftest()
    results = []
    for H, T in pairs:
        rng = random.Random(1000 * H + 10 * T + 7)
        t0 = time.time()
        if T == 0:
            r = control_T0(H, rng)
        elif T == 1:
            grids = {0: [(12, 12, 1), (20, 20, 1)], 1: [(12, 12, 2), (16, 16, 1), (24, 24, 1)],
                     2: [(12, 12, 2), (16, 16, 1), (24, 24, 1)], 3: [(12, 12, 2), (16, 16, 1), (24, 24, 1)],
                     4: [(10, 10, 2), (16, 16, 1), (24, 24, 1)], 5: [(8, 8, 2), (16, 16, 1), (24, 24, 1)]}[H]
            r = control_T1(H, rng, grids)
        else:
            D = H + 2
            ms = {2: (6, 10, 14), 3: (6, 9, 12), 4: (6, 8, 10), 5: (5, 7, 9), 6: (4, 6, 8)}[D]
            sub = {2: 64, 3: 12, 4: 6, 5: 4, 6: 3}[D]
            eseq = [Fr(1, 4 ** j) for j in range(1, {2: 8, 3: 8, 4: 6, 5: 5, 6: 5}[D])]
            mseq = {2: (24, 32), 3: (16, 22), 4: (12, 16), 5: (9, 11), 6: (7, 9)}[D]
            r = control_T2(H, rng, Fr(1, 4), Fr(1), ms, eseq, mseq, sub)
        r["time_total"] = round(time.time() - t0, 2)
        results.append(r)
        print(json.dumps(r, default=str), flush=True)
    return results


if __name__ == "__main__":
    main(sys.argv)
