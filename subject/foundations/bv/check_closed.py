"""[chk] Step 1: W_G, rho_n closed, basic; d y ^ Omega = 0; failure at kappa != 0 = scaling weight.

(i)   omega() reproduces htk.brute.density on admissible graphs (same conventions).
(ii)  composite graphs (N = Dn+2) and denser random graphs (N >= Dn+2): exact at rational points,
        iota_E Omega = 0,  d Omega = 0,  d y^i_e ^ Omega = 0  for all e, i
      (T = 1: Omega = U^{-1/2} W, checked as dW - dU ^ W / (2U) = 0).
(iii) T = 1, kappa != 0, admissible graphs: Omega^kappa = e^{P} U^{-1/2} sum_j R_j  (htk sign convention,
      kappa -> i kappa), R_j = part with j means;  d Omega^kappa = sum_j (j/2 + P) D_j vol != 0.
Run:  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/bv/check_closed.py
"""
import os
import random
import sys
import time
from fractions import Fraction as Fr

import sympy as sp
from sympy.polys.domains import QQ

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bvlib as bv
import htk
from htk import brute

S = sp.Symbol("s")
KS = QQ.frac_field(S)


def rand_t(rng, N):
    return [Fr(rng.randint(1, 12), rng.randint(1, 5)) for _ in range(N)]


def rand_lam(rng, G, H):
    return [[Fr(rng.randint(-6, 6), rng.randint(1, 3)) for _ in range(H)] for _ in range(G.nv - 1)]


def directional(G, t0, lam, H, T, j):
    t = [bv.kc(KS, x) for x in t0]
    t[j] = t[j] + KS.from_sympy(S)
    lamK = [[bv.kc(KS, x) for x in row] for row in lam]
    W, U, y = bv.omega(G, t, lamK, H, T, KS)
    return W, U, y


def check_point(G, H, T, t0, lam):
    """returns (basic_ok, closed_ok, dy_ok, nonzero)."""
    N = G.ne
    Wv, Uv, yv = {}, None, None
    dW, dU, dy = {}, [None] * N, {}
    for j in range(N):
        W, U, y = directional(G, t0, lam, H, T, j)
        for m, c in W.items():
            v0, v1 = bv.value_and_derivative(c, KS)
            if j == 0:
                Wv[m] = v0
            if v1 != 0 and not (m >> j & 1):
                mm = m | (1 << j)
                sg = bv.sign_merge(1 << j, m)
                dW[mm] = dW.get(mm, QQ(0)) + sg * v1
        u0, u1 = bv.value_and_derivative(U, KS)
        Uv, dU[j] = u0, u1
        for e in range(N):
            for i in range(H):
                v0, v1 = bv.value_and_derivative(y[e][i], KS)
                dy.setdefault((e, i), {})[1 << j] = v1
    Wv = {m: c for m, c in Wv.items() if c != 0}
    tq = [QQ(x.numerator, x.denominator) for x in t0]
    basic_ok = not bv.iota_E(Wv, tq, QQ)
    if T == 1:
        dUf = {1 << j: dU[j] / (2 * Uv) for j in range(N) if dU[j] != 0}
        corr = bv.wedge(dUf, Wv, QQ)
        dW = bv.add(dW, bv.scale(corr, -QQ(1), QQ), QQ)
    closed_ok = not {m: c for m, c in dW.items() if c != 0}
    dy_ok = all(not bv.wedge({m: c for m, c in f.items() if c != 0}, Wv, QQ) for f in dy.values())
    return basic_ok, closed_ok, dy_ok, bool(Wv)


def compare_htk(G, H, T, t0, lam):
    W, U, y = bv.omega(G, [QQ(x.numerator, x.denominator) for x in t0],
                       [[QQ(x.numerator, x.denominator) for x in r] for r in lam], H, T, QQ)
    N = G.ne
    m = (1 << (N - 1)) - 1
    c = W.get(m, QQ(0)) * (-1) ** (N - 1) / QQ(t0[N - 1].numerator, t0[N - 1].denominator)
    d = brute.density(G, t0, lam if H else None, T=T)
    ours = Fr(int(c.numerator), int(c.denominator))
    if T == 0:
        return ours == d.coeff
    return ours == d.coeff and Fr(int(U.numerator), int(U.denominator)) == d.radicand or (ours == 0 and d.coeff == 0)


# ------------------------------------------------------------------ (iii) kappa: scaling weight


def omega_kappa_parts(G, t, lam, kap, H, K):
    """R_j (forms) and P with Omega^kappa = e^{P} U^{-1/2} sum_j R_j,  T = 1, htk convention."""
    C = G.cycle_matrix()
    n, N = len(C), G.ne
    W0, U, y = bv.omega(G, t, lam, H, 0, K)   # U^{-H} prod psi
    wb = [row[0] for row in bv.network(G, t, [[k] for k in kap], 1, K)]
    P = sum((t[e] * wb[e] * wb[e] for e in range(N)), K.zero)
    Mi = bv.inverse([[sum((t[e] * C[r][e] * C[s][e] for e in range(N)), K.zero) for s in range(n)]
                     for r in range(n)], K)
    dM = [[bv.one_form([bv.kc(K, C[r][e] * C[s][e]) for e in range(N)], K) for s in range(n)] for r in range(n)]
    A = [[{} for _ in range(n)] for _ in range(n)]
    for r in range(n):
        for s_ in range(r + 1, n):
            acc = {}
            for a in range(n):
                for b in range(n):
                    if not K.is_zero(Mi[a][b]):
                        acc = bv.add(acc, bv.scale(bv.wedge(dM[r][a], dM[b][s_], K), Mi[a][b] * bv.kc(K, Fr(-1, 2)), K), K)
            A[r][s_] = acc
            A[s_][r] = bv.scale(acc, -K.one, K)
    mean = [bv.one_form([bv.kc(K, C[r][e]) * wb[e] for e in range(N)], K) for r in range(n)]

    def wick(idx):  # returns {j: form}
        if not idx:
            return {0: {0: K.one}}
        i0, rest = idx[0], idx[1:]
        out = {}
        for j, f in wick(rest).items():
            out[j + 1] = bv.add(out.get(j + 1, {}), bv.wedge(mean[i0], f, K), K)
        for p in range(len(rest)):
            for j, f in wick(rest[:p] + rest[p + 1:]).items():
                term = bv.wedge(A[i0][rest[p]], f, K)
                out[j] = bv.add(out.get(j, {}), term if p % 2 == 0 else bv.scale(term, -K.one, K), K)
        return out
    R = {j: bv.wedge(f, W0, K) for j, f in wick(list(range(n))).items()}
    return R, P, U


def kappa_check(G, H, t0, lam, kap):
    """E.grad D + N D  vs  sum_j (j/2 + P) D_j  at t0 (D = density); returns (lhs == rhs, lhs != 0)."""
    N = G.ne
    full = (1 << (N - 1)) - 1
    # D_j = e^P U^{-1/2} r_j,  r_j = (-1)^{N-1} R_j[full] / t_{N-1};  E.grad D / D = E.grad P - E.grad U/(2U) + ...
    tK = [bv.kc(KS, x) * (1 + KS.from_sympy(S)) for x in t0]   # scaling direction t -> (1+s) t
    lamK = [[bv.kc(KS, x) for x in r] for r in lam]
    kapK = [bv.kc(KS, x) for x in kap]
    R, P, U = omega_kappa_parts(G, tK, lamK, kapK, H, KS)
    sgn = (-1) ** (N - 1)
    P0, P1 = bv.value_and_derivative(P, KS)
    U0, U1 = bv.value_and_derivative(U, KS)
    lhs_over, rhs_over = QQ(0), QQ(0)   # divided by the common factor e^P U^{-1/2}
    for j, f in R.items():
        c = f.get(full, KS.zero) * sgn / tK[N - 1]
        r0, r1 = bv.value_and_derivative(c, KS)
        # E.grad (e^P U^{-1/2} r) = e^P U^{-1/2} (r P1 - r U1/(2 U0) + r1)
        lhs_over += r0 * P1 - r0 * U1 / (2 * U0) + r1 + N * r0
        rhs_over += (QQ(j, 2) + P0) * r0
    return lhs_over == rhs_over, lhs_over != 0


def main():
    rng = random.Random(20261214)
    t_start = time.time()
    print("check_closed.py  (exact, rational points)")
    # (i) agreement with htk
    cases = [((2, 0), htk.polygon(3)), ((3, 0), htk.polygon(4)), ((1, 1), htk.theta(1, 2, 2)[0]),
             ((2, 1), htk.theta(1, 3, 3)[0]), ((0, 1), htk.banana(3)), ((1, 0), htk.banana(4)),
             ((2, 0), htk.theta(1, 2, 2)[0]), ((1, 1), htk.polygon(3))]
    ok = 0
    for (H, T), G in cases:
        for _ in range(2):
            t0, lam = rand_t(rng, G.ne), rand_lam(rng, G, H)
            ok += compare_htk(G, H, T, t0, lam)
    print("(i)  omega = htk.brute.density on admissible graphs: %d/%d" % (ok, 2 * len(cases)))
    # (ii) closedness on composites and denser graphs
    tot = {"basic": 0, "closed": 0, "dy": 0, "nonzero": 0, "points": 0}
    for (H, T) in [(1, 0), (2, 0), (3, 0), (0, 1), (1, 1), (2, 1)]:
        D = H + T
        row = {"basic": 0, "closed": 0, "dy": 0, "nonzero": 0, "points": 0}
        for n in ([1, 2] if T == 0 else [2]):
            comps = bv.composites(D, n)
            pick = comps if len(comps) <= 6 else rng.sample(comps, 6)
            for (nv, E) in pick:
                G = bv.random_labelled(nv, E, rng)
                t0, lam = rand_t(rng, G.ne), rand_lam(rng, G, H)
                b, c, dy, nz = check_point(G, H, T, t0, lam)
                for k, v in zip(("basic", "closed", "dy", "nonzero"), (b, c, dy, nz)):
                    row[k] += v
                row["points"] += 1
        # denser graphs: add one or two random extra edges to a composite (degree nD <= N-3)
        for n in ([1] if T == 0 else [2]):
            comps = bv.composites(D, n)
            for (nv, E) in rng.sample(comps, min(3, len(comps))):
                E2 = list(E) + [tuple(rng.sample(range(nv), 2))]
                G = bv.random_labelled(nv, E2, rng)
                t0, lam = rand_t(rng, G.ne), rand_lam(rng, G, H)
                b, c, dy, nz = check_point(G, H, T, t0, lam)
                for k, v in zip(("basic", "closed", "dy", "nonzero"), (b, c, dy, nz)):
                    row[k] += v
                row["points"] += 1
        print("(ii) (H,T)=(%d,%d): points %d  basic %d  closed %d  dy^Omega=0 %d  (nonzero forms %d)"
              % (H, T, row["points"], row["basic"], row["closed"], row["dy"], row["nonzero"]))
        for k in tot:
            tot[k] += row[k]
    print("(ii) total: points %d  basic %d  closed %d  dy %d  nonzero %d" %
          (tot["points"], tot["basic"], tot["closed"], tot["dy"], tot["nonzero"]))
    # negative control: drop the -dU^W/(2U) term at T = 1 (must fail)
    fails = tried = 0
    for (H, T) in [(0, 1), (1, 1)]:
        used = 0
        for (nv, E) in bv.composites(H + T, 2):
            if used == 3:
                break
            G = bv.random_labelled(nv, E, rng)
            t0, lam = rand_t(rng, G.ne), rand_lam(rng, G, H)
            W0, _, _ = bv.omega(G, [bv.kc(QQ, x) for x in t0], [[bv.kc(QQ, x) for x in r] for r in lam], H, T, QQ)
            if not any(x != 0 for x in W0.values()):
                continue
            used += 1
            tried += 1
            dW = {}
            for j in range(G.ne):
                W, U, y = directional(G, t0, lam, H, T, j)
                for m, cc in W.items():
                    v0, v1 = bv.value_and_derivative(cc, KS)
                    if v1 != 0 and not (m >> j & 1):
                        mm = m | (1 << j)
                        dW[mm] = dW.get(mm, QQ(0)) + bv.sign_merge(1 << j, m) * v1
            fails += bool({m: x for m, x in dW.items() if x != 0})
    print("(ii) negative control (T=1 without the U^{-1/2} term, graphs with W != 0): %d/%d give dW != 0" % (fails, tried))
    # (iii) kappa
    good = nz = cnt = 0
    for (H, G) in [(0, htk.banana(3)), (0, htk.banana(5)), (1, htk.theta(1, 2, 2)[0]), (1, htk.polygon(3)),
                   (2, htk.theta(1, 3, 3)[0]), (2, htk.theta(2, 2, 3)[0])]:
        if G.loops % 2:
            continue
        for _ in range(2):
            t0, lam = rand_t(rng, G.ne), rand_lam(rng, G, H)
            kap = [Fr(rng.randint(-4, 4), rng.randint(1, 3)) for _ in range(G.nv - 1)]
            a, b = kappa_check(G, H, t0, lam, kap)
            good += a
            nz += b
            cnt += 1
    print("(iii) kappa != 0: E.grad D + N D = sum_j (j/2+P) D_j  %d/%d;  d Omega^kappa != 0  %d/%d" % (good, cnt, nz, cnt))
    print("runtime %.1f s" % (time.time() - t_start))


if __name__ == "__main__":
    main()
