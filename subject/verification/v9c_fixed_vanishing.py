"""s05 Corollary cor:fixedvanish (eq:fixedvanish), data of Definition def:fixed (eq:fixedprop).
Direct fiber integral, no Isserlis/Pfaffian: for a real direction with bulk vertices V_b, fixed V_f (X_f held),
theta_e = (B_b du_b)_e + (B_f dX_f)_e - (u_e/t_e) dt_e, u_e = (B_b u_b + B_f X_f)_e; the coefficient of
[du_b] ^ dt_R in wedge_e theta_e is det of the coefficient matrix (generators du_b first, then dt_0..dt_{N-1});
F_R = int coefficient * prod_e t_e^{-1/2} e^{-u_e^2/t_e} e^{2 i kappa.u_b} prod_v pi^{-1/2} du_v, computed by
Gauss-Hermite quadrature after Cholesky whitening of Lambda_bb (exact for the polynomial part when kappa = 0).
Factorization over directions (Fubini) => eq:fixed = +-(fiber forms of the directions, wedged); in addition the
joint two-direction fiber integral is computed directly for small graphs (block D=2, both real, in R)."""
import itertools
import math
import random
import sys
import time

import numpy as np

rng = random.Random(9003)
np.seterr(all="ignore")   # Accelerate matmul raises spurious FP flags; results are checked for finiteness
T0 = time.time()


def log(*a):
    print(*a, flush=True)


def random_graph(nv, N):
    while True:
        edges = []
        for v in range(1, nv):                      # random spanning tree
            edges.append((v, rng.randrange(v)) if rng.random() < 0.5 else (rng.randrange(v), v))
        while len(edges) < N:
            a, b = rng.sample(range(nv), 2)
            edges.append((a, b))
        rng.shuffle(edges)
        return edges


def incidence(nv, edges):
    B = np.zeros((len(edges), nv))
    for e, (a, b) in enumerate(edges):
        B[e, a] += 1
        B[e, b] -= 1
    return B


def gh(k):
    z, w = np.polynomial.hermite.hermgauss(k)
    return z, w


def quad_points(Lbb, mean, k):
    """u_b = mean + L^{-T} z, z on the GH product grid; returns (U (P,nb), W (P,)) with sum W g(u) =
    int g(u) e^{-(u-mean)^T Lbb (u-mean)} du."""
    nb = Lbb.shape[0]
    Lc = np.linalg.cholesky(Lbb)
    z, w = gh(k)
    grid = np.array(list(itertools.product(range(k), repeat=nb)), dtype=np.int64)
    Z = z[grid]
    W = np.prod(w[grid], axis=1) / np.prod(np.diag(Lc))
    Ub = mean[None, :] + np.linalg.solve(Lc.T, Z.T).T
    return Ub, W


def ff_edges(edges, Vf):
    return sum(1 for a, b in edges if a in Vf and b in Vf)


def fiber_form(edges, nv, Vf, t, Xf=None, kappa=None, k=None, with_dXf=False):
    """dt-form {R (tuple of generators): F_R} of one real direction; generators dt_0..dt_{N-1} (and dX_f, labels
    N.., if with_dXf; otherwise dX_f = 0)."""
    N = len(edges)
    B = incidence(nv, edges)
    Vb = [v for v in range(nv) if v not in Vf]
    Bb, Bf = B[:, Vb], B[:, Vf]
    nb = len(Vb)
    m = N - nb
    ti = 1.0 / t
    Lbb = Bb.T @ (ti[:, None] * Bb)
    Xf = np.zeros(len(Vf)) if Xf is None else np.asarray(Xf, float)
    Lbf = Bb.T @ (ti[:, None] * Bf)
    Lff = Bf.T @ (ti[:, None] * Bf)
    mean = -np.linalg.solve(Lbb, Lbf @ Xf)
    schur = Xf @ Lff @ Xf - (Lbf @ Xf) @ np.linalg.solve(Lbb, Lbf @ Xf)
    if k is None:
        k = (m + 2) // 2 + 1 if kappa is None else (16 if nb <= 3 else 9)
    Ub, W = quad_points(Lbb, mean, k)
    W = W * np.prod(t) ** -0.5 * math.pi ** (-nb / 2) * math.exp(-schur)
    if kappa is not None:
        W = W * np.exp(2j * (Ub @ np.asarray(kappa, float)))
    ue = Ub @ Bb.T + (Bf @ Xf)[None, :]                       # (P, N)
    P = Ub.shape[0]
    nf = len(Vf) if with_dXf else 0
    Mx = np.zeros((P, N, nb + N + nf))
    Mx[:, :, :nb] = Bb[None, :, :]
    for e in range(N):
        Mx[:, e, nb + e] = -ue[:, e] / t[e]
    if nf:
        Mx[:, :, nb + N:] = Bf[None, :, :]
    out, scale = {}, 0.0
    for R in itertools.combinations(range(N + nf), m):
        cols = list(range(nb)) + [nb + e for e in R]
        d = np.linalg.det(Mx[:, :, cols])
        out[R] = np.sum(W * d)
        scale = max(scale, float(np.sum(np.abs(W) * np.abs(d))))
    assert np.isfinite(scale) and all(np.isfinite(v) for v in out.values())
    return out, m, scale


def wedge(F, G):
    out = {}
    for R, a in F.items():
        for S, b in G.items():
            if set(R) & set(S):
                continue
            seq = list(R) + list(S)
            inv = sum(1 for i in range(len(seq)) for j in range(i + 1, len(seq)) if seq[i] > seq[j])
            key = tuple(sorted(seq))
            out[key] = out.get(key, 0) + (-1) ** inv * a * b
    return out


def fmax(F):
    return max((abs(v) for v in F.values()), default=0.0)


def single_direction(ntr=400):
    log("== m_a odd (X_f=0, kappa=0): every coefficient of the fiber form vanishes; controls kappa != 0, X_f != 0")
    cnt = ok = 0
    ctl_k = ctl_x = nx2 = 0
    worst = 0.0
    sizes = set()
    while cnt < ntr:
        nv = rng.randint(2, 6)
        N = rng.randint(nv, min(2 * nv + 2, 10))
        edges = random_graph(nv, N)
        Vf = sorted(rng.sample(range(nv), rng.randint(1, nv - 1)))
        m = N - (nv - len(Vf))
        if m % 2 == 0 or m > N or nv - len(Vf) > 4:
            continue
        if ff_edges(edges, Vf):
            continue          # theta_e = 0 identically for an edge between fixed vertices at X_f = 0 (trivial zero)
        t = np.exp(np.array([rng.uniform(-2, 2) for _ in range(N)]))
        F, _, sc = fiber_form(edges, nv, Vf, t)
        r = fmax(F) / sc
        worst = max(worst, r)
        cnt += 1
        sizes.add((nv, N, m))
        if r < 1e-12:
            ok += 1
        kap = [rng.choice([-1, 1]) * rng.uniform(0.3, 1.0) for _ in range(nv - len(Vf))]
        Fk, _, sck = fiber_form(edges, nv, Vf, t, kappa=kap)
        if fmax(Fk) / sck > 1e-4:
            ctl_k += 1
        if len(Vf) >= 2:          # |V_f| = 1: X_f is a translation of all u (no effect)
            nx2 += 1
            Xf = [rng.uniform(-1, 1) for _ in Vf]
            Fx, _, scx = fiber_form(edges, nv, Vf, t, Xf=Xf, with_dXf=True)
            if fmax(Fx) / scx > 1e-4:
                ctl_x += 1
    log("m_a odd: %d/%d graphs with max|F_R|/scale < 1e-12 (worst %.1e); (|V|,N,m_a) classes %d; controls nonzero: kappa != 0 %d/%d, X_f != 0 (|V_f| >= 2, dX_f components kept) %d/%d"
        % (ok, cnt, worst, len(sizes), ctl_k, cnt, ctl_x, nx2))


def two_directions(ntr=300):
    log("== V^a_f = V^a'_f, m_a even, 2 m_a <= N-1 (X_f=0, kappa=0): G_a ^ G_a' = 0; controls (m_a + m_a' <= N-1) V_f != V'_f, kappa^a != kappa^a'")
    cnt = ok = c1 = c1n = c2 = c2n = zero = 0
    worst = worst2 = 0.0
    sizes = set()
    while cnt < ntr:
        nv = rng.randint(3, 7)
        N = rng.randint(nv, 10)
        edges = random_graph(nv, N)
        nf = rng.randint(1, nv - 1)
        Vf = sorted(rng.sample(range(nv), nf))
        m = N - (nv - nf)
        if m % 2 or m == 0 or 2 * m > N - 1 or nv - nf > 4 or ff_edges(edges, Vf):
            continue
        t = np.exp(np.array([rng.uniform(-2, 2) for _ in range(N)]))
        F, _, sc = fiber_form(edges, nv, Vf, t)
        if fmax(F) / sc < 1e-8:
            zero += 1         # F = 0 identically (e.g. cut vertex with odd blocks): not a test of F ^ F = 0
            continue
        W = wedge(F, F)
        r = fmax(W) / max(sc * sc, 1e-300)
        worst = max(worst, r)
        r2 = fmax(W) / fmax(F) ** 2
        worst2 = max(worst2, r2)
        cnt += 1
        sizes.add((nv, N, m))
        if r2 < 1e-12:
            ok += 1
        # control 1: different fixed set with even m'
        for _ in range(20):
            Vf2 = sorted(rng.sample(range(nv), rng.randint(1, nv - 1)))
            m2 = N - (nv - len(Vf2))
            if Vf2 != Vf and max(len(Vf), len(Vf2)) >= 2 and m2 % 2 == 0 and m2 > 0 and m + m2 <= N - 1 \
                    and nv - len(Vf2) <= 4 and not ff_edges(edges, Vf2):
                F2, _, sc2 = fiber_form(edges, nv, Vf2, t)
                if fmax(F2) / sc2 < 1e-8:
                    continue      # F' = 0 identically
                c1 += 1
                if fmax(wedge(F, F2)) / (fmax(F) * fmax(F2)) > 1e-6:
                    c1n += 1
                break
        # control 2: same V_f, kappa^a != kappa^a'
        k1 = [rng.uniform(-0.6, 0.6) for _ in range(nv - nf)]
        k2 = [rng.uniform(-0.6, 0.6) for _ in range(nv - nf)]
        if nv - nf <= 4:
            Fa, _, sa = fiber_form(edges, nv, Vf, t, kappa=k1)
            Fb, _, sb = fiber_form(edges, nv, Vf, t, kappa=k2)
            if fmax(Fa) / sa > 1e-8 and fmax(Fb) / sb > 1e-8:
                c2 += 1
                if fmax(wedge(Fa, Fb)) / (fmax(Fa) * fmax(Fb)) > 1e-6:
                    c2n += 1
    log("same V_f, F != 0: %d/%d with max|(F^F)_R|/max|F_R|^2 < 1e-12 (worst %.1e; /scale^2 worst %.1e); skipped F = 0: %d; (|V|,N,m_a) classes %d (%s)"
        % (ok, cnt, worst2, worst, zero, len(sizes), sorted(sizes)[:12]))
    log("controls nonzero (max|F^F'|/(max|F| max|F'|) > 1e-6): V_f != V'_f (max |V_f| >= 2) %d/%d; kappa^a != kappa^a' %d/%d" % (c1n, c1, c2n, c2))


def joint_fiber(edges, nv, t, Vf0, Vf1, kq=3):
    """direct joint fiber integral of wedge_e (p^0_e ^ p^1_e) over u^0_b, u^1_b (both real, X_f = 0, kappa = 0)."""
    N = len(edges)
    B = incidence(nv, edges)
    Vb0 = [v for v in range(nv) if v not in Vf0]
    Vb1 = [v for v in range(nv) if v not in Vf1]
    nb0, nb1 = len(Vb0), len(Vb1)
    ti = 1.0 / t
    L0 = B[:, Vb0].T @ (ti[:, None] * B[:, Vb0])
    L1 = B[:, Vb1].T @ (ti[:, None] * B[:, Vb1])
    U0, W0 = quad_points(L0, np.zeros(nb0), kq)
    U1, W1 = quad_points(L1, np.zeros(nb1), kq)
    i0, i1 = np.meshgrid(np.arange(len(W0)), np.arange(len(W1)), indexing='ij')
    i0, i1 = i0.ravel(), i1.ravel()
    W = W0[i0] * W1[i1] * np.prod(t) ** -1.0 * math.pi ** (-(nb0 + nb1) / 2)
    ue0 = U0[i0] @ B[:, Vb0].T
    ue1 = U1[i1] @ B[:, Vb1].T
    P = len(W)
    Mx = np.zeros((P, 2 * N, nb0 + nb1 + N))      # generators: du^0_b, du^1_b, dt
    for e in range(N):
        Mx[:, 2 * e, :nb0] = B[e, Vb0]
        Mx[:, 2 * e, nb0 + nb1 + e] = -ue0[:, e] / t[e]
        Mx[:, 2 * e + 1, nb0:nb0 + nb1] = B[e, Vb1]
        Mx[:, 2 * e + 1, nb0 + nb1 + e] = -ue1[:, e] / t[e]
    Fj = {}
    for R in itertools.combinations(range(N), 2 * N - nb0 - nb1):
        cols = list(range(nb0 + nb1)) + [nb0 + nb1 + e for e in R]
        Fj[R] = np.sum(W * np.linalg.det(Mx[:, :, cols]))
    sign = (-1) ** ((N * (N - 1) // 2) + (N - nb0) * nb1)   # wedge_e (p0_e p1_e) -> [du0_b][du1_b] F0 F1
    return Fj, sign


def joint_direct(ntr=10):
    log("== joint fiber integral over two real directions (D=2 block), full wedge_e (p^0_e ^ p^1_e), GH in 2|V_b| dims;")
    log("   same V_f (claim, F != 0) and a control V'_f with F0 ^ F1 != 0 (checks the factorization sign)")
    done = tries = 0
    while done < ntr and tries < 20000:
        tries += 1
        nv = rng.randint(4, 7)
        N = rng.randint(nv, 7)
        edges = random_graph(nv, N)
        Vf = sorted(rng.sample(range(nv), rng.randint(1, nv - 1)))
        nb = nv - len(Vf)
        m = N - nb
        if m % 2 or m == 0 or 2 * m > N - 1 or nb > 4 or ff_edges(edges, Vf):
            continue
        t = np.exp(np.array([rng.uniform(-1.5, 1.5) for _ in range(N)]))
        F0, _, s0 = fiber_form(edges, nv, Vf, t)
        if fmax(F0) / s0 < 1e-8:
            continue
        ctl = None
        for r in range(1, nv):
            for c in itertools.combinations(range(nv), r):
                c = list(c)
                m1 = N - (nv - len(c))
                if c == Vf or m1 % 2 or m1 == 0 or m + m1 > N - 1 or nv - len(c) > 4 or ff_edges(edges, c):
                    continue
                F1, _, s1 = fiber_form(edges, nv, c, t)
                Wd = wedge(F0, F1)
                if fmax(F1) / s1 > 1e-8 and fmax(Wd) / (fmax(F0) * fmax(F1)) > 1e-6:
                    ctl = (c, F1, Wd)
                    break
            if ctl:
                break
        if ctl is None:
            continue
        Fj, sg = joint_fiber(edges, nv, t, Vf, Vf)
        same = fmax(Fj) / fmax(F0) ** 2
        c, F1, Wd = ctl
        Fc, sgc = joint_fiber(edges, nv, t, Vf, c)
        diff = max(abs(Fc.get(R, 0) - sgc * Wd.get(R, 0)) for R in set(Fc) | set(Wd)) / fmax(Wd)
        done += 1
        log("|V|=%d N=%d V_f=%s m=%d: joint (same V_f) max|F|/max|F0|^2 = %.1e; control V'_f=%s: max|joint| = %.3e, "
            "|joint - (+-)F0^F1|/max|F0^F1| = %.1e" % (nv, N, Vf, m, same, c, fmax(Fc), diff))


if __name__ == "__main__":
    single_direction()
    two_directions()
    joint_direct()
    log("total %.1fs" % (time.time() - T0))
