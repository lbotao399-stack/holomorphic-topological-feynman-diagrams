"""v11e: s09 prop:G2T1, thm:thetaT1, thm:omega2T1 (Steps 3, 4 kernel values; H=1 symmetry).  Own code (vlib, v10_lib).
K_Theta at T=1, kappa=0 exactly: Omega = i^{nT} U^{-H-1/2} W (vlib.kernel_form, W = R ^ prod psi, R = (-1)^{n/2} Pf A),
f := i^{nT} U^n D_W, ansatz = all degree-2 monomials in t (solved exactly, validated at 4 further points, homogeneity),
then int_{RP^{N-1}} f U^{-q} iota_E vol, q = H + 5/2: path simplices (t_e -> T_k^{l_k}/l_k!, 1 -> T_k^{l_k-1}/(l_k-1)!),
int_{RP^2} prod T_k^{p_k} U^{-q} = prod_k Gamma(q-p_k-1)/Gamma(q), U = T1T2+T2T3+T3T1; Gamma(m+1/2) = (2m)! sqrt(pi)/(4^m m!).
K/pi exact rational.
Run: python3 v11e_thetaT1.py"""
import itertools
import math
import os
import random
import sys
import time
from fractions import Fraction as Fr

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import v10_lib  # noqa: E402
import vlib  # noqa: E402

T0 = time.time()
NFAIL = 0
rng = random.Random(11055)


def log(*a):
    print(*a, flush=True)


def check(name, ok, detail=""):
    global NFAIL
    NFAIL += (not ok)
    log(("PASS " if ok else "FAIL ") + name + ("  " + detail if detail else ""))


def head(s):
    log("-" * 100)
    log(s)


def admissible(nv, edges, D):
    N = len(edges)
    if (D - 1) * N != D * nv - D - 1:
        return False
    for r in range(2, nv + 1):
        for S in itertools.combinations(range(nv), r):
            Ss = set(S)
            IS = sum(1 for p, q in edges if p in Ss and q in Ss)
            if IS and (D - 1) * IS > D * r - D - 1:
                return False
    return True


def trees(m):
    out = {v10_lib.canon(1, []): (1, [])}
    for k in range(2, m + 1):
        new = {}
        for nv, ed in out.values():
            for v in range(nv):
                e2 = ed + [(v, nv)]
                c = v10_lib.canon(nv + 1, e2)
                if c not in new:
                    new[c] = (nv + 1, e2)
        out = new
    return list(out.values())


def theta(l1, l2, l3):
    """labels v_{1,1..l1-1}, v_{2,..}, v_{3,..}, w, u (root, last); edges P1, P2, P3 along w -> ... -> u."""
    ls = (l1, l2, l3)
    lab = {}
    k = 0
    for i, l in enumerate(ls):
        for j in range(1, l):
            lab[(i, j)] = k
            k += 1
    w, u = k, k + 1
    edges = []
    paths = []
    for i, l in enumerate(ls):
        seq = [w] + [lab[(i, j)] for j in range(1, l)] + [u]
        pe = []
        for a, b in zip(seq[:-1], seq[1:]):
            pe.append(len(edges))
            edges.append((a, b))
        paths.append(pe)
    return k + 2, edges, lab, w, u, paths


def G2T1_list(H):
    D = H + 1
    return [(a, b, c) for a in range(1, D + 1) for b in range(a, D + 1) for c in range(b, D + 1) if a + b + c == 2 * H + 3]


def p3(Nn):
    return sum(1 for a in range(Nn + 1) for b in range(a, Nn + 1) for c in range(b, Nn + 1) if a + b + c == Nn)


# ====================================================================== prop:G2T1
head("prop:G2T1: connected loopless multigraphs |V|=2D, |I|=2D+1, D=H+1; eq:admissible at D; = Theta list; count")
BUD = float(os.environ.get("V11E_G2_BUDGET", "300"))
t1 = time.time()
counts = {}
for H in range(0, 5):
    if time.time() - t1 > BUD:
        break
    D = H + 1
    m = 2 * D
    seen = {}
    for nv, ed in trees(m):
        pairs = [(a, b) for a in range(m) for b in range(a + 1, m)]
        for i in range(len(pairs)):
            for j in range(i, len(pairs)):
                e2 = ed + [pairs[i], pairs[j]]
                c = v10_lib.canon(m, e2)
                if c not in seen:
                    seen[c] = e2
    admc = {v10_lib.canon(m, e) for e in seen.values() if admissible(m, e, D)}
    th = {v10_lib.canon(*theta(*ls)[:2]) for ls in G2T1_list(H)}
    counts[H] = (len(seen), len(admc), admc == th)
    log("   H=%d (D=%d): %d classes, %d admissible, admissible == {Theta: l_k <= H+1, sum 2H+3} %s (%.1fs)"
        % (H, D, len(seen), len(admc), admc == th, time.time() - t1))
check("prop:G2T1: G_{H,1}(2) = Theta list (eq:G2T1), H<=%d" % max(counts), all(c[2] for c in counts.values()), str(counts))
ok = all(len(G2T1_list(H)) == p3(H) == ((H + 3) ** 2 + 6) // 12 for H in range(0, 41))
check("|G_{H,1}(2)| = p_{<=3}(H) = floor((H+3)^2/12 + 1/2), H<=40", ok)

# ====================================================================== thm:thetaT1
head("thm:thetaT1: own exact K_Theta at T=1, kappa=0 (kernel numerator + path simplices + Dirichlet) vs eq:thetaT1")


def f_numer(nv, edges, H, lam, t):
    G = vlib.Graph(nv, edges)
    W, net = vlib.kernel_form(G, t, H, 1, lam=lam)
    D = vlib.density_from_top(W, t, len(edges))
    n = len(edges) - nv + 1
    return -D * net["U"] ** n          # i^{nT} = i^2 = -1


def solve_lin(A, b):
    n = len(A)
    M = [list(A[i]) + [b[i]] for i in range(n)]
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None:
            return None
        M[c], M[p] = M[p], M[c]
        pv = M[c][c]
        M[c] = [x / pv for x in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                fct = M[r][c]
                M[r] = [x - fct * y for x, y in zip(M[r], M[c])]
    return [M[i][n] for i in range(n)]


def gamma_half_over_sqrtpi(m):
    """Gamma(m + 1/2)/sqrt(pi)."""
    return Fr(math.factorial(2 * m), 4 ** m * math.factorial(m))


def K_theta_own(ls, H, lam):
    """returns K/pi (exact), validity flag, bound flag (support = one edge on each of two distinct paths)."""
    nv, edges, lab, w, u, paths = theta(*ls)
    N = len(edges)
    mons = list(itertools.combinations_with_replacement(range(N), 2))
    for _ in range(3):
        pts = [[Fr(rng.randint(1, 40), rng.randint(1, 9)) for _ in range(N)] for _ in range(len(mons) + 4)]
        vals = [f_numer(nv, edges, H, lam, t) for t in pts]
        A = [[t[a] * t[b] for (a, b) in mons] for t in pts]
        sol = solve_lin(A[:len(mons)], vals[:len(mons)])
        if sol is not None:
            break
    valid = all(sum(s * r for s, r in zip(sol, A[i])) == vals[i] for i in range(len(mons), len(mons) + 4))
    homog = f_numer(nv, edges, H, lam, [3 * x for x in pts[0]]) == 9 * vals[0]
    pathof = {e: k for k, pe in enumerate(paths) for e in pe}
    bound = all(c == 0 or (a != b and pathof[a] != pathof[b]) for c, (a, b) in zip(sol, mons))
    # q = H + 5/2; Gamma(q - p_k - 1) = Gamma(H + 3/2 - p_k), m_k = H + 1 - p_k; Gamma(q) = Gamma(H + 2 + 1/2)
    K = Fr(0)
    for c, (a, b) in zip(sol, mons):
        if c == 0:
            continue
        aa = [0, 0, 0]
        aa[pathof[a]] += 1
        aa[pathof[b]] += 1
        same = a == b
        pf = Fr(1)
        gam = Fr(1)
        for k in range(3):
            l = ls[k]
            if aa[k] == 0:
                pf /= math.factorial(l - 1)
            elif aa[k] == 1:
                pf /= math.factorial(l)
            else:
                pf *= Fr(2 if same else 1, math.factorial(l + 1))   # int s_e^2, s_e s_f over the simplex
            p = l - 1 + aa[k]
            gam *= gamma_half_over_sqrtpi(H + 1 - p)
        gam /= gamma_half_over_sqrtpi(H + 2)
        K += c * pf * gam                                    # pi^{3/2} / pi^{1/2} = pi
    return K, valid and homog, bound


def det_cols(cols):
    if not cols:
        return Fr(1)
    return vlib.det([[c[i] for c in cols] for i in range(len(cols))])


def perm_sign(seq):
    s = 0
    for i in range(len(seq)):
        for j in range(i + 1, len(seq)):
            s += seq[i] > seq[j]
    return -1 if s % 2 else 1


def Sp(a, b, c, H):
    k = H - len(a)
    tot = Fr(0)
    if k < 0 or k > len(c):
        return tot
    for T in itertools.combinations(range(len(c)), k):
        Tc = [i for i in range(len(c)) if i not in T]
        sg = perm_sign(list(T) + Tc)
        tot += sg * det_cols(a + [c[i] for i in T]) * det_cols(b + [c[i] for i in Tc])
    return tot


def K_formula(ls, H, lam):
    """(line 1 / pi, line 2 / pi) of eq:thetaT1."""
    nv, edges, lab, w, u, paths = theta(*ls)
    l1, l2, l3 = ls
    bl = [[lam[lab[(i, j)]] for j in range(1, ls[i])] for i in range(3)]
    sp = Sp(bl[0], bl[1], bl[2], H)
    lb = [H + 1 - l for l in ls]
    sg = (-1) ** (math.comb(H, 2) + l1 * l2 + 1)
    g3 = gamma_half_over_sqrtpi(lb[0]) * gamma_half_over_sqrtpi(lb[1]) * gamma_half_over_sqrtpi(lb[2])
    line1 = Fr(sg, 2) * g3 / (gamma_half_over_sqrtpi(H + 1) * math.factorial(l1 - 1) * math.factorial(l2 - 1)
                              * math.factorial(l3 - 1)) * sp
    pr = Fr(1)
    for k in range(3):
        pr *= Fr(math.factorial(2 * lb[k]), math.factorial(lb[k]) * math.factorial(ls[k] - 1))
    line2 = sg * 2 * Fr(math.factorial(H + 1), math.factorial(2 * H + 2)) * pr * sp
    return line1, line2


def rand_lam(nv, H):
    return [[Fr(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(H)] for _ in range(nv - 1)]


HMAX = int(os.environ.get("V11E_HMAX", "4"))
cnt = [0, 0, 0, 0, 0]
t1 = time.time()
for H in range(0, HMAX + 1):
    for ls in G2T1_list(H):
        nv = theta(*ls)[0]
        for rep in range(3 if H <= 3 else 1):
            lam = rand_lam(nv, H)
            Ko, okv, okb = K_theta_own(ls, H, lam)
            F1, F2 = K_formula(ls, H, lam)
            cnt[0] += 1
            cnt[1] += okv
            cnt[2] += okb
            cnt[3] += Ko == F1 == F2
            cnt[4] += Ko != 0
            if not (Ko == F1 == F2):
                log("   mismatch", H, ls, "own K/pi", Ko, "line1", F1, "line2", F2)
    log("   H=%d: %d graphs (%.1fs)" % (H, len(G2T1_list(H)), time.time() - t1))
check("eq:thetaT1 (both lines) = own exact K_Theta, all Theta in G_{H,1}(2), H<=%d, random rational lambda (lambda_w too)" % HMAX,
      cnt[0] == cnt[1] == cnt[3], "%d/%d; numerator valid %d; nonzero %d" % (cnt[3], cnt[0], cnt[1], cnt[4]))
check("prop:nspcost support at T=1, n=2: f has degree 2, one edge on each of two distinct paths", cnt[2] == cnt[0],
      "%d/%d" % (cnt[2], cnt[0]))
K0, ok0, _ = K_theta_own((1, 1, 1), 0, [[]])
check("H=0: K_Theta111 = pi (calc:controls row (0,1))", ok0 and K0 == 1, "K/pi = %s" % K0)

# ====================================================================== thm:omega2T1
head("thm:omega2T1: Steps 3, 4 kernel values (own K), prefactors, H=1 symmetry of f_Theta122")


def slots(ls):
    nv, edges, lab, w, u, paths = theta(*ls)
    return nv, w, u, [lab[(i, j)] for i in range(3) for j in range(1, ls[i])]


def legs_sum0(k, H):
    L_ = [[Fr(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(H)] for _ in range(k - 1)]
    return L_ + [[-sum(l[x] for l in L_) for x in range(H)]]


def br(a, b):
    return det_cols([a, b]) if len(a) == 2 else a[0] * b[0]


okv3 = [0, 0]
for _ in range(3):
    legs = legs_sum0(2, 1)
    nv, w, u, sl = slots((1, 2, 2))
    lam = [[Fr(0)] for _ in range(nv - 1)]
    for s, lg in zip(sl, legs):
        lam[s] = lg
    K, okv, _ = K_theta_own((1, 2, 2), 1, lam)
    okv3[0] += 1
    okv3[1] += okv and K == Fr(-1, 3) * lam[sl[0]][0] * lam[sl[1]][0]
check("Step 3: K_Theta122 = -(pi/3) lambda_v21 lambda_v31 (H=1, lambda_w = lambda_u = 0)", okv3[0] == okv3[1],
      "%d/%d" % (okv3[1], okv3[0]))
ok4 = [0, 0, 0]
for _ in range(3):
    legs = legs_sum0(4, 2)
    for tau in itertools.permutations(range(4)):
        for ls, c0 in (((1, 3, 3), Fr(-1, 20)), ((2, 2, 3), Fr(1, 30))):
            nv, w, u, sl = slots(ls)
            lam = [[Fr(0)] * 2 for _ in range(nv - 1)]
            for s, lg in zip(sl, tau):
                lam[s] = legs[lg]
            K, okv, _ = K_theta_own(ls, 2, lam)
            target = c0 * br(lam[sl[0]], lam[sl[1]]) * br(lam[sl[2]], lam[sl[3]])
            ok4[0] += 1
            ok4[1] += okv and K == target
            ok4[2] += K != 0
check("Step 4: K_Theta133 = -(pi/20)[l21,l22][l31,l32], K_Theta223 = (pi/30)[l11,l21][l31,l32], all 24 tau, sum legs 0",
      ok4[0] == ok4[1], "%d/%d (nonzero %d)" % (ok4[1], ok4[0], ok4[2]))
check("Step 4: (1/4)(-pi/20, pi/30) = (pi/240)(-3, 2)",
      (Fr(1, 4) * Fr(-1, 20), Fr(1, 4) * Fr(1, 30)) == (Fr(-3, 240), Fr(2, 240)))


# Lie algebras (H=1 symmetry)
def from_matrices(basis):
    d = len(basis)
    Bm = np.array([b.flatten() for b in basis]).T
    cst = np.zeros((d, d, d))
    for a in range(d):
        for b in range(d):
            com = basis[a] @ basis[b] - basis[b] @ basis[a]
            cst[a, b] = np.linalg.lstsq(Bm, com.flatten(), rcond=None)[0]
    g = np.array([[np.trace(x @ y) for y in basis] for x in basis])
    return cst, g


def gl(n_):
    bs = []
    for i in range(n_):
        for j in range(n_):
            m_ = np.zeros((n_, n_))
            m_[i, j] = 1
            bs.append(m_)
    return from_matrices(bs)


def sl2():
    return from_matrices([np.array([[1., 0], [0, -1]]), np.array([[0., 1], [0, 0]]), np.array([[0., 0], [1, 0]])])


def so4():
    bs = []
    for i in range(4):
        for j in range(i + 1, 4):
            m_ = np.zeros((4, 4))
            m_[i, j], m_[j, i] = 1, -1
            bs.append(m_)
    return from_matrices(bs)


def diamond():
    cst = np.zeros((4, 4, 4))
    cst[0, 1, 2], cst[1, 0, 2] = 1, -1
    cst[0, 2, 1], cst[2, 0, 1] = -1, 1
    cst[1, 2, 3], cst[2, 1, 3] = 1, -1
    g = np.zeros((4, 4))
    g[1, 1] = g[2, 2] = 1
    g[0, 3] = g[3, 0] = 1
    return cst, g


def ffrak(cst, g, xs):
    d = g.shape[0]
    F = np.einsum("bce,ea->abc", cst, g)
    gi = np.linalg.inv(g)
    Fup = np.einsum("abc,ai,bj,ck->ijk", F, gi, gi, gi)

    def ad(x):
        return np.einsum("a,abc->cb", x, cst)
    Rs = []
    for k in range(3):
        R = np.eye(d)
        for x in xs[k]:
            R = np.einsum("ij,jk->ik", R, ad(x))
        Rs.append(R)
    val = float(np.einsum("ijk,abc,ai,bj,ck->", Fup, F, Rs[0], Rs[1], Rs[2]))
    assert np.isfinite(val)
    return val


nrng = np.random.default_rng(11055)
res = []
for name, (cst, g) in (("gl2", gl(2)), ("gl3", gl(3)), ("sl2", sl2()), ("so4", so4()), ("diamond", diamond())):
    for _ in range(2):
        x1, x2 = nrng.normal(size=g.shape[0]), nrng.normal(size=g.shape[0])
        a = ffrak(cst, g, [[], [x1], [x2]])
        b = ffrak(cst, g, [[], [x2], [x1]])
        res.append((name, a - b, a))
okS = all(abs(d_) < 1e-9 * (1 + abs(a)) for _, d_, a in res) and any(abs(a) > 1e-6 for _, _, a in res)
check("Step 3: f_Theta122(x1,x2) = f_Theta122(x2,x1) (gl2, gl3, sl2, so4, Nappi-Witten diamond) => H=1: omega_2 = 0",
      okS, "; ".join("%s: diff %.1e, value %.3g" % r for r in res[::2]))

log("=" * 100)
log("v11e: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
