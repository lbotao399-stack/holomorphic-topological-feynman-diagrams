"""v11d: s09 prop:G2, thm:theta, lem:rank, lem:weight (arithmetic), thm:omega2, cor:anomall.  Own code (vlib, v10_lib).
K_Theta exactly: f = U^n D_W (vlib.kernel_form, exact), f = sum_{e_k in P_k} c t_{e1} t_{e2} t_{e3} (ansatz, solved exactly at
random rational t, validated at 4 further points and by degree-3 homogeneity), then
int_{RP^{N-1}} t_{e1}t_{e2}t_{e3}/U^{H+2} iota_E vol = prod_k (1/l_k!) * Gamma-Dirichlet over (T_1,T_2,T_3), U = T1T2+T2T3+T3T1:
  int_{RP^2} prod T_k^{p_k} U^{-q} = prod_k Gamma(q-p_k-1)/Gamma(q)   (T_k = 1/u_k).
Run: python3 v11d_twoloop.py"""
import itertools
import json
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
import v11_lib as L  # noqa: E402
import vlib  # noqa: E402

T0 = time.time()
NFAIL = 0
rng = random.Random(11044)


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


# ====================================================================== prop:G2
head("prop:G2: connected loopless multigraphs |V|=2H, |I|=2H+1; admissible = Theta list; count formula")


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


def G2_list(H):
    return [(a, b, c) for a in range(1, H + 1) for b in range(a, H + 1) for c in range(b, H + 1) if a + b + c == 2 * H + 1]


BUD = float(os.environ.get("V11D_G2_BUDGET", "400"))
t1 = time.time()
counts = {}
for H in range(1, 6):
    if time.time() - t1 > BUD:
        break
    m = 2 * H
    seen = {}
    for nv, ed in trees(m):
        pairs = [(a, b) for a in range(m) for b in range(a + 1, m)]
        for i in range(len(pairs)):
            for j in range(i, len(pairs)):
                e2 = ed + [pairs[i], pairs[j]]
                c = v10_lib.canon(m, e2)
                if c not in seen:
                    seen[c] = e2
    adm = [e for e in seen.values() if admissible(m, e, H)]
    th = {v10_lib.canon(*theta(*ls)[:2]) for ls in G2_list(H)}
    admc = {v10_lib.canon(m, e) for e in adm}
    counts[H] = (len(seen), len(adm), admc == th)
    log("   H=%d: %d classes, %d admissible, admissible == {Theta_l1l2l3} %s (%.1fs)" % (H, len(seen), len(adm), admc == th,
                                                                                    time.time() - t1))
exp = {1: 1, 2: 11, 3: 110, 4: 1067, 5: 10218}
check("prop:G2 classes (calc:anom2: 1, 11, 110, 1067, 10218) and admissible set = Theta list, H<=%d" % max(counts),
      all(counts[H][0] == exp[H] and counts[H][2] for H in counts), str(counts))


def p3(Nn):
    return sum(1 for a in range(Nn + 1) for b in range(a, Nn + 1) for c in range(b, Nn + 1) if a + b + c == Nn)


ok = True
for H in range(1, 41):
    Nn = H - 1
    c3 = Fr(1) if Nn % 3 == 0 else Fr(-1, 2)
    step5 = Fr((Nn + 3) ** 2, 12) - Fr(7, 72) + Fr((-1) ** Nn, 8) + Fr(2, 9) * c3
    ok &= len(G2_list(H)) == p3(Nn) == ((H + 2) ** 2 + 6) // 12 == step5
check("|G_{H,0}(2)| = p_{<=3}(H-1) = floor((H+2)^2/12 + 1/2) = Step 5 partial fractions, H<=40", ok)
ok = all(abs(Fr(-7, 72) + Fr(s, 8) + Fr(2, 9) * c) <= Fr(32, 72) for s in (1, -1) for c in (Fr(1), Fr(-1, 2)))
check("Step 5: |-7/72 + (-1)^N/8 + (2/9)c_3(N)| <= 32/72 < 1/2", ok)


# ====================================================================== thm:theta
head("thm:theta: own exact K_Theta (kernel numerator + Dirichlet integrals) vs eq:theta")


def f_numer(nv, edges, H, lam, t):
    G = vlib.Graph(nv, edges)
    W, net = vlib.kernel_form(G, t, H, 0, lam=lam)
    D = vlib.density_from_top(W, t, len(edges))
    return D * net["U"] ** (len(edges) - nv + 1)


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


def K_theta_own(ls, H, lam):
    nv, edges, lab, w, u, paths = theta(*ls)
    N = len(edges)
    mons = list(itertools.product(*paths))
    for _ in range(3):
        pts = [[Fr(rng.randint(1, 40), rng.randint(1, 9)) for _ in range(N)] for _ in range(len(mons) + 4)]
        vals = [f_numer(nv, edges, H, lam, t) for t in pts]
        A = [[t[a] * t[b] * t[c] for (a, b, c) in mons] for t in pts]
        sol = solve_lin(A[:len(mons)], vals[:len(mons)])
        if sol is not None:
            break
    valid = all(sum(s * r for s, r in zip(sol, A[i])) == vals[i] for i in range(len(mons), len(mons) + 4))
    t = pts[0]
    homog = f_numer(nv, edges, H, lam, [2 * x for x in t]) == 8 * vals[0]
    q = H + 2
    K = Fr(0)
    for c, (a, b, cc) in zip(sol, mons):
        pf = Fr(1)
        for l in ls:
            pf /= math.factorial(l)
        gam = Fr(1)
        for l in ls:
            gam *= math.factorial(q - l - 2)              # Gamma(q - p_k - 1), p_k = l_k
        gam /= math.factorial(q - 1)
        K += c * pf * gam
    return K, valid and homog


def det_cols(cols):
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
    for T in itertools.combinations(range(len(c)), k):
        Tc = [i for i in range(len(c)) if i not in T]
        sg = perm_sign(list(T) + Tc)
        tot += sg * det_cols(a + [c[i] for i in T]) * det_cols(b + [c[i] for i in Tc])
    return tot


def K_theta_formula(ls, H, lam):
    nv, edges, lab, w, u, paths = theta(*ls)
    l1, l2, l3 = ls
    phi = {w: Fr(1), u: Fr(0)}
    for (i, j), v in lab.items():
        phi[v] = Fr(ls[i] - j, ls[i])
    lamv = {v: lam[v] for v in range(nv - 1)}
    lstar = [sum(phi[v] * lamv[v][x] for v in lamv) for x in range(H)]
    bl = [[lamv[lab[(i, j)]] for j in range(1, ls[i])] for i in range(3)]
    sp = Sp([lstar] + bl[0], [lstar] + bl[1], bl[2], H)
    lb = [H - l for l in ls]
    pref = Fr((-1) ** (math.comb(H + 1, 2) + l1 * l2) * math.factorial(lb[0]) * math.factorial(lb[1]) * math.factorial(lb[2]),
              math.factorial(H + 1) * math.factorial(l1 - 1) * math.factorial(l2 - 1) * math.factorial(l3 - 1))
    return pref * sp


def rand_lam(nv, H):
    return [[Fr(rng.randint(-9, 9), rng.randint(1, 5)) for _ in range(H)] for _ in range(nv - 1)]


cnt = [0, 0, 0]
KCACHE = {}
for H in range(1, 6):
    for ls in G2_list(H):
        nv = theta(*ls)[0]
        for rep in range(3 if H <= 4 else 1):
            lam = rand_lam(nv, H)
            Ko, okv = K_theta_own(ls, H, lam)
            Kf = K_theta_formula(ls, H, lam)
            cnt[0] += 1
            cnt[1] += okv and Ko == Kf
            cnt[2] += Ko != 0
            if Ko != Kf:
                log("   mismatch", ls, Ko, Kf)
check("eq:theta = own exact K_Theta, all Theta in G_{H,0}(2), H<=5, random rational lambda", cnt[0] == cnt[1],
      "%d/%d (nonzero %d)" % (cnt[1], cnt[0], cnt[2]))

# special values
lam_w = Fr(rng.randint(1, 9), rng.randint(1, 5))
K111, ok111 = K_theta_own((1, 1, 1), 1, [[lam_w]])
check("K_Theta111 = lambda_w^2/2", ok111 and K111 == lam_w ** 2 / 2, "lambda_w=%s: K=%s" % (lam_w, K111))


def legs3():
    while True:
        L3 = [[Fr(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(3)] for _ in range(3)]
        L4 = [-(L3[0][x] + L3[1][x] + L3[2][x]) for x in range(3)]
        legs = L3 + [L4]
        if det_cols(L3) != 0:
            return legs


def slots(ls):
    nv, edges, lab, w, u, paths = theta(*ls)
    return nv, w, u, [lab[(i, j)] for i in range(3) for j in range(1, ls[i])]


ok133 = ok223 = okD = True
for _ in range(2):
    legs = legs3()
    Delta = det_cols(legs[:3])
    for tau in itertools.permutations(range(4)):
        for ls, target in (((1, 3, 3), -Delta ** 2 / 432), ((2, 2, 3), Fr(0))):
            nv, w, u, sl = slots(ls)
            lam = [[Fr(0)] * 3 for _ in range(nv - 1)]
            for s, leg in zip(sl, tau):
                lam[s] = legs[leg]
            K, okv = K_theta_own(ls, 3, lam)
            if ls == (1, 3, 3):
                ok133 &= okv and K == target
                nv_, w_, u_, sl_ = slots(ls)
                # [lambda_{v21}, lambda_{v31}, lambda_{v32}] = sgn(tau) Delta ; slots order v21, v22, v31, v32
                okD &= det_cols([lam[sl[0]], lam[sl[2]], lam[sl[3]]]) == perm_sign(list(tau)) * Delta
            else:
                ok223 &= okv and K == target
check("H=3, lambda_w=lambda_u=0, 4 legs with sum 0, all 24 tau: K_Theta133(lambda_tau) = -Delta^2/432", ok133)
check("H=3: K_Theta223(lambda_tau) = 0, all 24 tau", ok223)
check("H=3: [lambda_v21, lambda_v31, lambda_v32](lambda_tau) = sgn(tau) Delta", okD)

# ====================================================================== lem:rank
head("lem:rank: K(g lambda) = (det g)^n K(lambda); dim span < H => 0 (K level on Theta; form level on atlas graphs)")
cntK = [0, 0, 0, 0]
for H in (2, 3, 4):
    for ls in G2_list(H):
        nv = theta(*ls)[0]
        lam = rand_lam(nv, H)
        g = [[Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(H)] for _ in range(H)]
        dg = vlib.det(g)
        if dg == 0:
            continue
        glam = [[sum(g[i][j] * l[j] for j in range(H)) for i in range(H)] for l in lam]
        K1, o1 = K_theta_own(ls, H, lam)
        K2, o2 = K_theta_own(ls, H, glam)
        cntK[0] += 1
        cntK[1] += o1 and o2 and K2 == dg ** 2 * K1
        A = [[Fr(rng.randint(-5, 5)) for _ in range(H - 1)] for _ in range(H)]
        mu = [[Fr(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(H - 1)] for _ in range(nv - 1)]
        lowl = [[sum(A[i][j] * m[j] for j in range(H - 1)) for i in range(H)] for m in mu]
        K3, o3 = K_theta_own(ls, H, lowl)
        cntK[2] += 1
        cntK[3] += o3 and K3 == 0
check("K level, Theta graphs H=2,3,4: (det g)^2 covariance; rank H-1 sources => K=0", cntK[0] == cntK[1] and cntK[2] == cntK[3],
      "%d/%d; %d/%d" % (cntK[1], cntK[0], cntK[3], cntK[2]))
ATL = json.load(open(os.path.join(HERE, "..", "atlas", "graphs.json")))["graphs"]
pool = [g for g in ATL if g["ne"] <= 10 and g["D"] >= 2]
rng.shuffle(pool)
cf = [0, 0, 0, 0]
for gr in pool[:40]:
    nv, edges, H, n = gr["nv"], [tuple(e) for e in gr["edges"]], gr["D"], gr["n"]
    G = vlib.Graph(nv, edges)
    t = [Fr(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(len(edges))]
    lam = rand_lam(nv, H)
    g = [[Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(H)] for _ in range(H)]
    dg = vlib.det(g)
    if dg == 0:
        continue
    glam = [[sum(g[i][j] * l[j] for j in range(H)) for i in range(H)] for l in lam]
    W1, _ = vlib.kernel_form(G, t, H, 0, lam=lam)
    W2, _ = vlib.kernel_form(G, t, H, 0, lam=glam)
    cf[0] += 1
    cf[1] += all(W2.get(k, 0) == dg ** n * W1.get(k, 0) for k in set(W1) | set(W2)) and bool(W1)
    A = [[Fr(rng.randint(-5, 5)) for _ in range(H - 1)] for _ in range(H)]
    mu = [[Fr(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(H - 1)] for _ in range(nv - 1)]
    lowl = [[sum(A[i][j] * m[j] for j in range(H - 1)) for i in range(H)] for m in mu]
    W3, _ = vlib.kernel_form(G, t, H, 0, lam=lowl)
    cf[2] += 1
    cf[3] += not W3
check("form level, atlas graphs (T=0, D=H<=%d, N<=10): Omega(g lambda) = (det g)^n Omega(lambda) != 0; rank H-1 => Omega == 0"
      % max(g["D"] for g in pool[:40]), cf[0] == cf[1] and cf[2] == cf[3], "%d/%d; %d/%d" % (cf[1], cf[0], cf[3], cf[2]))

# ====================================================================== thm:omega2
head("thm:omega2: H=1, H=2, H=3 formula; reductive alternation")
nv, w, u, sl = slots((1, 1, 1))
check("H=1: G_{1,0}(2) = {Theta111}, 2H-2 = 0 slots (omega_2 independent of x)", G2_list(1) == [(1, 1, 1)] and sl == [])
nv, w, u, sl = slots((1, 2, 2))
okH2 = True
for _ in range(3):
    lv = [Fr(rng.randint(-9, 9), rng.randint(1, 4)) for _ in range(2)]
    for tau in itertools.permutations(range(2)):
        legs = [lv, [-x for x in lv]]
        lam = [[Fr(0)] * 2 for _ in range(nv - 1)]
        for s, leg in zip(sl, tau):
            lam[s] = legs[leg]
        K, okv = K_theta_own((1, 2, 2), 2, lam)
        okH2 &= okv and K == 0
check("H=2: G_{2,0}(2) = {Theta122}; legs lambda, -lambda: K_Theta122 = 0 for both tau => omega_2 = 0",
      G2_list(2) == [(1, 2, 2)] and okH2)


def aut_count(nv, edges):
    """|Aut| of a multigraph: vertex permutations preserving the edge multiset, times parallel-edge permutations."""
    from collections import Counter
    E = Counter(tuple(sorted(e)) for e in edges)
    deg = [0] * nv
    for p, q in edges:
        deg[p] += 1
        deg[q] += 1
    cnt_ = 0
    for pm in itertools.permutations(range(nv)):
        if any(deg[pm[v]] != deg[v] for v in range(nv)):
            continue
        if Counter(tuple(sorted((pm[p], pm[q]))) for p, q in E.elements()) == E:
            cnt_ += 1
    par = 1
    for m_ in E.values():
        par *= math.factorial(m_)
    return cnt_ * par


A133 = aut_count(*theta(1, 3, 3)[:2])
A223 = aut_count(*theta(2, 2, 3)[:2])
check("|Aut Theta133| = 4 (|Aut Theta223| = %d); G_{3,0}(2) = {Theta133, Theta223}" % A223,
      A133 == 4 and G2_list(3) == [(1, 3, 3), (2, 2, 3)])
check("H=3 prefactor: N_2 * (1/|Aut|) * (-1/432) = -N_2/1728", Fr(1, A133) * Fr(-1, 432) == Fr(-1, 1728))


# Lie algebras by structure constants + invariant metric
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
    # J, P1, P2, T: [J,P1]=P2, [J,P2]=-P1, [P1,P2]=T; <P_i,P_j>=delta, <J,T>=1
    cst = np.zeros((4, 4, 4))
    cst[0, 1, 2], cst[1, 0, 2] = 1, -1
    cst[0, 2, 1], cst[2, 0, 1] = -1, 1
    cst[1, 2, 3], cst[2, 1, 3] = 1, -1
    g = np.zeros((4, 4))
    g[1, 1] = g[2, 2] = 1
    g[0, 3] = g[3, 0] = 1
    return cst, g


def ffrak(cst, g, xs, ls):
    """f_Theta(x) = sum f(t^a,t^b,t^c) f(R1 t_a, R2 t_b, R3 t_c); xs: list per path of the leg vectors on its slots."""
    d = g.shape[0]
    # F_abc = f(e_a, e_b, e_c) = g(e_a, [e_b, e_c]) = sum_e c_bc^e g_ea
    F = np.einsum("bce,ea->abc", cst, g)
    gi = np.linalg.inv(g)
    Fup = np.einsum("abc,ai,bj,ck->ijk", F, gi, gi, gi)          # f(t^i, t^j, t^k), t^i = sum_a gi[a,i] e_a

    def ad(x):
        return np.einsum("a,abc->cb", x, cst)                   # (ad_x)_{c b}: [x, e_b] = sum_c ad[c,b] e_c
    Rs = []
    for k in range(3):
        R = np.eye(d)
        for x in xs[k]:
            R = np.einsum("ij,jk->ik", R, ad(x))
        Rs.append(R)
    val = float(np.einsum("ijk,abc,ai,bj,ck->", Fup, F, Rs[0], Rs[1], Rs[2]))
    assert np.isfinite(val)
    return val


def alt_sum(cst, g, legs, sym=False):
    tot = 0.0
    for tau in itertools.permutations(range(4)):
        xs = [[], [legs[tau[0]], legs[tau[1]]], [legs[tau[2]], legs[tau[3]]]]
        tot += (1 if sym else perm_sign(list(tau))) * ffrak(cst, g, xs, (1, 3, 3))
    return tot


nrng = np.random.default_rng(11044)
res = []
for name, (cst, g) in (("gl2", gl(2)), ("gl3", gl(3)), ("gl4", gl(4)), ("sl2", sl2()), ("so4", so4())):
    for _ in range(2):
        legs = [nrng.normal(size=g.shape[0]) for _ in range(4)]
        a = alt_sum(cst, g, legs)
        s = alt_sum(cst, g, legs, sym=True)
        res.append((name, a, s))
okR = all(abs(a) < 1e-9 * (1 + abs(s)) and abs(s) > 1e-6 for _, a, s in res)
check("reductive (gl2, gl3, gl4, sl2, so4), 2 random leg sets each: sum_tau sgn(tau) f_Theta133(x_tau) = 0; symmetric sum != 0",
      okR, "; ".join("%s: %.1e / %.3g" % r for r in res[::2]))
cst, g = diamond()
dvals = [alt_sum(cst, g, [nrng.normal(size=4) for _ in range(4)]) for _ in range(2)]
log("   non-reductive quadratic (Nappi-Witten diamond, 4-dim): alternating sum = %s" % ", ".join("%.4g" % v for v in dvals))

# ====================================================================== cor:anomall
head("cor:anomall (ii): T=0, H=3 graphs: no leaves, b = 4 degree-2 vertices when degrees <= 3; K = c Delta^n")
A3 = [g_ for g_ in ATL if g_["D"] == 3]
leaf = 0
b4 = [0, 0]
for g_ in A3:
    deg = [0] * g_["nv"]
    for p, q in g_["edges"]:
        deg[p] += 1
        deg[q] += 1
    leaf += min(deg) < 2
    if max(deg) <= 3:
        b4[0] += 1
        b4[1] += sum(1 for x in deg if x == 2) == 4
check("atlas D=3 (T=0, H=3) graphs: min degree >= 2; max degree <= 3 => exactly 4 degree-2 vertices",
      leaf == 0 and b4[0] == b4[1] and b4[0] > 0, "%d graphs, leaves %d; degree<=3: %d/%d with b=4" % (len(A3), leaf, b4[1], b4[0]))
okn = [0, 0]
for g_ in [x for x in A3 if x["n"] == 3][:15]:
    nv, edges = g_["nv"], [tuple(e) for e in g_["edges"]]
    G = vlib.Graph(nv, edges)
    t = [Fr(rng.randint(1, 30), rng.randint(1, 9)) for _ in range(len(edges))]
    lam = rand_lam(nv, 3)
    gm = [[Fr(rng.randint(-5, 5), rng.randint(1, 3)) for _ in range(3)] for _ in range(3)]
    dg = vlib.det(gm)
    if dg == 0:
        continue
    glam = [[sum(gm[i][j] * l[j] for j in range(3)) for i in range(3)] for l in lam]
    W1, _ = vlib.kernel_form(G, t, 3, 0, lam=lam)
    W2, _ = vlib.kernel_form(G, t, 3, 0, lam=glam)
    s = Fr(rng.randint(2, 9))
    W3, _ = vlib.kernel_form(G, t, 3, 0, lam=[[s * x for x in l] for l in lam])
    okn[0] += 1
    okn[1] += all(W2.get(k, 0) == dg ** 3 * W1.get(k, 0) and W3.get(k, 0) == s ** 9 * W1.get(k, 0) for k in W1) and bool(W1)
check("n=3, H=3 atlas graphs: Omega(g lambda) = (det g)^3 Omega, degree 3n = 9 in lambda (=> K = c Delta^3)",
      okn[0] == okn[1] and okn[0] > 0, "%d/%d" % (okn[1], okn[0]))

log("=" * 100)
log("v11d: %d FAIL; wall %.1f s" % (NFAIL, time.time() - T0))
