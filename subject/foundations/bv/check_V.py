"""[chk] Lemma lem:V = hypothesis (V) of Thm thm:bv at T = 1: proof chain of V_T1.md, each step separately, exact.

Lemma: T = 1, kappa = 0, D = H + 1, G' connected, S' subset of edges, D l(S') >= |S'| >= 1  =>  Omega_{G'} = 0.
At rational t, lambda (sympy QQ); C = htk cycle_matrix(), C' = fundamental cycles of a Kruskal tree taking
S'-edges first, rows of S'-cotree edges first (l of them); Omega = U^{-1/2} W  (bvlib.omega):
  s1  C' B = 0;  C'_{re} = 0 (r < l, e not in S');  g C = C', |det g| = 1;  U' = det(g)^2 U;  W' = det(g)^{1-H} W
      (W = 0 on over-saturated cases: the law is tested with W != 0 on the n1 cases)
  s2  Phi = prod_{i<H, r<l} psi'^i_r:  all monomials in dt_{S'}, degree H l
  s3  deg_{S'} A'_{rs} >= [r<l] + [s<l]
  s4  deg_{S'} Pf(A') >= l   (min over monomials = l: recorded)
  s5  iota_E Pf(A') = 0,  iota_E psi'^i_r = 0;  beta -> iota_E(vol_{S'} ^ beta) injective on Lambda^{n-l}<dt_R>
  s6  Xi = Pf(A') ^ Phi = 0
  s7  W' = 0,  W = 0,  htk.brute.density = 0 (when N = Dn+1)
Negative controls:
  n1  S' with D l(S') = |S'| - 1 (saturated, incl. S' = I) in admissible graphs: Xi basic, deg_{S'} Xi >= |S'|-1, Xi != 0
  n2a A -> A~ = -1/2 dM ^ dM (no M^{-1}) on cases with D l = |S'|, Pf(A') != 0, Phi != 0:
      deg_{S'} Pf(A~) >= l, iota_E Xi~ != 0, Xi~ != 0
  n2b y -> y + delta (delta random rational, breaks KVL, iota_E psi~ != 0) in Phi, same cases: deg_{S'} >= D l, Xi~ != 0
Graph sets:
  P   non-admissible pieces G_A, G/A of the T = 1 composites of check_quadratic.py: (1,1), (2,1), n = 2
  T   all tight (N = Dn+1) connected loopless multigraphs, min degree >= 2, not locally admissible: (1,1) n = 2, 4; (2,1) n = 2
  R   random graphs with an over-saturated core: (1,1), (2,1), (3,1); tight and non-tight N
Run:  python3 subject/atlas/guard.py --rss 2000 --wall 1200 -- python3 subject/foundations/bv/check_V.py
"""
import itertools
import os
import random
import sys
import time
from fractions import Fraction as Fr

from sympy.polys.domains import QQ

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bvlib as bv
from htk import Graph, brute

K = QQ


def q(x):
    return QQ(x.numerator, x.denominator)


def popc(m):
    return bin(m).count("1")


def sdeg_min(f, Smask):
    """min over monomials of the dt_{S'}-degree; None for the zero form."""
    return min((popc(m & Smask) for m in f), default=None)


def ell_of(nv, edges, S):
    vs = {v for e in S for v in edges[e]}
    return len(S) - len(vs) + bv.components(vs, [edges[e] for e in S]) if S else 0


def adapted(G, Sp):
    """Kruskal tree with S'-edges first; fundamental cycles, S'-cotree rows first. Returns (C', l)."""
    Sset = set(Sp)
    order = sorted(range(G.ne), key=lambda e: (e not in Sset, e))
    parent = list(range(G.nv))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    tree = []
    for e in order:
        a, b = G.edges[e]
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[ra] = rb
            tree.append(e)
    tree = sorted(tree)
    C = G.fundamental_cycles(tree)
    cot = G.cotree(tree)
    first = [k for k, c in enumerate(cot) if c in Sset]
    rest = [k for k, c in enumerate(cot) if c not in Sset]
    return [C[k] for k in first + rest], len(first)


def amat(C, t, use_inverse=True):
    """A_{rs} = -1/2 sum_{ab} dM_{ra} (M^{-1})_{ab} ^ dM_{bs};  use_inverse=False: M^{-1} -> 1 (control n2)."""
    n, N = len(C), len(t)
    M = [[sum((t[e] * C[r][e] * C[s][e] for e in range(N) if C[r][e] and C[s][e]), K.zero) for s in range(n)]
         for r in range(n)]
    Mi = bv.inverse(M, K) if use_inverse else [[K.one if a == b else K.zero for b in range(n)] for a in range(n)]
    dM = [[bv.one_form([bv.kc(K, C[r][e] * C[s][e]) for e in range(N)], K) for s in range(n)] for r in range(n)]
    half = bv.kc(K, Fr(-1, 2))
    A = [[{} for _ in range(n)] for _ in range(n)]
    for r in range(n):
        for s in range(r + 1, n):
            acc = {}
            for a in range(n):
                for b in range(n):
                    if not K.is_zero(Mi[a][b]):
                        acc = bv.add(acc, bv.scale(bv.wedge(dM[r][a], dM[b][s], K), Mi[a][b] * half, K), K)
            A[r][s] = acc
            A[s][r] = bv.scale(acc, -K.one, K)
    return A


def psi_forms(G, C, t, lam, H):
    y = bv.network(G, t, lam, H, K)
    return [[bv.one_form([bv.kc(K, C[r][e]) * y[e][i] for e in range(G.ne)], K) for r in range(len(C))]
            for i in range(H)]


def injective(Smask, N, t, k):
    """rank of beta -> iota_E(vol_{S'} ^ beta) on Lambda^k<dt_R> equals binom(|R|, k)."""
    R = [e for e in range(N) if not Smask >> e & 1]
    if k < 0 or k > len(R):
        return True
    cols = []
    for J in itertools.combinations(R, k):
        mJ = sum(1 << e for e in J)
        cols.append(bv.iota_E({Smask | mJ: bv.sign_merge(Smask, mJ) * K.one}, t, K))
    keys = sorted({m for c in cols for m in c})
    mat = [[c.get(m, K.zero) for c in cols] for m in keys]
    # rank by elimination
    rank, rows = 0, [list(r) for r in mat]
    ncol = len(cols)
    for c in range(ncol):
        p = next((i for i in range(rank, len(rows)) if not K.is_zero(rows[i][c])), None)
        if p is None:
            continue
        rows[rank], rows[p] = rows[p], rows[rank]
        inv = K.one / rows[rank][c]
        for i in range(len(rows)):
            if i != rank and not K.is_zero(rows[i][c]):
                f = rows[i][c] * inv
                rows[i] = [x - f * z for x, z in zip(rows[i], rows[rank])]
        rank += 1
    return rank == ncol


STEPS = ["s1", "s2", "s3", "s4", "s5", "s6", "s7"]


def basis_law(G, Smask, C0, C1, ell, t, lam, H):
    """s1: C' B = 0, support of rows r < l, g C = C', U' = det(g)^2 U, W' = det(g)^{1-H} W; returns (ok, W != 0)."""
    N, n = G.ne, len(C0)
    B = G.incidence()
    cb = all(sum(C1[r][e] * B[e][v] for e in range(N)) == 0 for r in range(n) for v in range(G.nv - 1))
    sup = all(C1[r][e] == 0 for r in range(ell) for e in range(N) if not Smask >> e & 1)
    C0K = [[bv.kc(K, x) for x in r] for r in C0]
    C1K = [[bv.kc(K, x) for x in r] for r in C1]
    Gram = [[sum((C0K[a][e] * C0K[b][e] for e in range(N)), K.zero) for b in range(n)] for a in range(n)]
    rhs = [[sum((C0K[a][e] * C1K[b][e] for e in range(N)), K.zero) for b in range(n)] for a in range(n)]
    gT = bv.solve(Gram, rhs, K)
    g = [[gT[b][a] for b in range(n)] for a in range(n)]
    gC = all(sum((g[r][s] * C0K[s][e] for s in range(n)), K.zero) == C1K[r][e] for r in range(n) for e in range(N))
    W0, U0, _ = bv.omega(G, t, lam, H, 1, K, C=C0)
    W1, U1, _ = bv.omega(G, t, lam, H, 1, K, C=C1)
    dg = bv.det(g, K)
    fac = dg ** (1 - H) if H <= 1 else K.one / dg ** (H - 1)
    ok = cb and sup and gC and dg * dg == K.one and U1 == dg * dg * U0 and W1 == bv.scale(W0, fac, K)
    return ok, bool(W0)


def check_case(G, Sp, H, rng, use_brute):
    """over-saturated S' in G: returns dict step -> bool, plus info."""
    D = H + 1
    N = G.ne
    Smask = sum(1 << e for e in Sp)
    t0 = [Fr(rng.randint(1, 12), rng.randint(1, 5)) for _ in range(N)]
    lam0 = [[Fr(rng.randint(-6, 6), rng.randint(1, 3)) for _ in range(H)] for _ in range(G.nv - 1)]
    t = [q(x) for x in t0]
    lam = [[q(x) for x in r] for r in lam0]
    C0 = G.cycle_matrix()
    C1, ell = adapted(G, Sp)
    n = len(C0)
    out = {}
    # s1
    out["s1"], _ = basis_law(G, Smask, C0, C1, ell, t, lam, H)
    # s2
    psi = psi_forms(G, C1, t, lam, H)
    Phi = {0: K.one}
    for i in range(H):
        for r in range(ell):
            Phi = bv.wedge(Phi, psi[i][r], K)
    out["s2"] = all((m & ~Smask) == 0 and popc(m) == H * ell for m in Phi)
    # s3
    A = amat(C1, t)
    out["s3"] = all(sdeg_min(A[r][s], Smask) is None or sdeg_min(A[r][s], Smask) >= (r < ell) + (s < ell)
                    for r in range(n) for s in range(n) if r != s)
    # s4
    Pf = bv.pfaffian(A, K)
    dPf = sdeg_min(Pf, Smask)
    out["s4"] = dPf is None or dPf >= ell
    # s5
    basic = not bv.iota_E(Pf, t, K) and all(not bv.iota_E(psi[i][r], t, K) for i in range(H) for r in range(n))
    out["s5"] = basic and injective(Smask, N, t, n + H * ell - len(Sp))
    # s6
    Xi = bv.wedge(Pf, Phi, K)
    out["s6"] = not Xi
    # s7
    W0, _, _ = bv.omega(G, t, lam, H, 1, K, C=C0)
    W1, _, _ = bv.omega(G, t, lam, H, 1, K, C=C1)
    ok7 = not W1 and not W0
    if use_brute:
        ok7 = ok7 and brute.density(G, t0, lam0 if H else None, T=1).coeff == 0
    out["s7"] = ok7
    info = {"Pf_nz": bool(Pf), "Phi_nz": bool(Phi), "sharp": dPf == ell, "ell": ell,
            "strict": D * ell > len(Sp)}
    # n2a: A~ = -1/2 dM ^ dM
    At = amat(C1, t, use_inverse=False)
    Pft = bv.pfaffian(At, K)
    Xit = bv.wedge(Pft, Phi, K)
    dPft = sdeg_min(Pft, Smask)
    info["n2a_deg"] = dPft is None or dPft >= ell
    info["n2a_fail"] = bool(Xit) and bool(bv.iota_E(Xit, t, K))
    # n2b: psi~ with y -> y + delta (delta random, violates KVL)
    y = bv.network(G, t, lam, H, K)
    yd = [[y[e][i] + q(Fr(rng.randint(-5, 5), rng.randint(1, 4))) for i in range(H)] for e in range(N)]
    Phib = {0: K.one}
    for i in range(H):
        for r in range(ell):
            Phib = bv.wedge(Phib, bv.one_form([bv.kc(K, C1[r][e]) * yd[e][i] for e in range(N)], K), K)
    Xib = bv.wedge(Pf, Phib, K)
    info["n2b_deg"] = sdeg_min(Xib, Smask) is None or sdeg_min(Xib, Smask) >= D * ell
    info["n2b_fail"] = bool(Xib) and bool(bv.iota_E(Xib, t, K))
    return out, info


def check_control(G, Sp, H, rng):
    """n1: D l(S') = |S'| - 1: Xi basic, deg >= |S'| - 1, Xi != 0, component of S'-degree |S'| - 1 != 0."""
    N = G.ne
    Smask = sum(1 << e for e in Sp)
    t = [q(Fr(rng.randint(1, 12), rng.randint(1, 5))) for _ in range(N)]
    lam = [[q(Fr(rng.randint(-6, 6), rng.randint(1, 3))) for _ in range(H)] for _ in range(G.nv - 1)]
    C1, ell = adapted(G, Sp)
    law, Wnz = basis_law(G, Smask, G.cycle_matrix(), C1, ell, t, lam, H)
    psi = psi_forms(G, C1, t, lam, H)
    Phi = {0: K.one}
    for i in range(H):
        for r in range(ell):
            Phi = bv.wedge(Phi, psi[i][r], K)
    Pf = bv.pfaffian(amat(C1, t), K)
    Xi = bv.wedge(Pf, Phi, K)
    basic = not bv.iota_E(Xi, t, K)
    d = sdeg_min(Xi, Smask)
    return basic, d is None or d >= len(Sp) - 1, bool(Xi), d == len(Sp) - 1, law, Wnz, law and Wnz


def over_sets(G, D, cap, rng):
    """over-saturated S' (D l >= |S'|, S' != empty): (number, sample of <= cap; equality, connected first)."""
    eq, strict = [], []
    for k in range(1, G.ne + 1):
        for S in itertools.combinations(range(G.ne), k):
            l = ell_of(G.nv, G.edges, S)
            if D * l >= k:
                vs = {v for e in S for v in G.edges[e]}
                conn = bv.components(vs, [G.edges[e] for e in S]) == 1
                (eq if D * l == k and conn else strict).append(S)
    tot = len(eq) + len(strict)
    pick = rng.sample(eq, min(len(eq), cap - 1)) if eq else []
    pick += rng.sample(strict, min(len(strict), cap - len(pick)))
    return tot, pick


def has_bridge(G):
    base = bv.components(range(G.nv), G.edges)
    return any(bv.components(range(G.nv), G.edges[:e] + G.edges[e + 1:]) > base for e in range(G.ne))


def enumerate_tight(D, n, admissible):
    nv, N = (D - 1) * n + 2, D * n + 1
    pairs = list(itertools.combinations(range(nv), 2))
    seen, out = set(), []
    for combo in itertools.combinations_with_replacement(pairs, N):
        deg = [0] * nv
        for a, b in combo:
            deg[a] += 1
            deg[b] += 1
        if min(deg) < 2 or deg != sorted(deg, reverse=True):
            continue
        if bv.components(range(nv), combo) != 1:
            continue
        if bv.locally_admissible(nv, combo, D) != admissible:
            continue
        key = bv.canon(nv, combo)
        if key not in seen:
            seen.add(key)
            out.append((nv, key))
    return out


CORES = {   # (name, edges on vertices 0..k-1)
    2: [("double edge", [(0, 1), (0, 1)]), ("K4", [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]),
        ("two double edges", [(0, 1), (0, 1), (1, 2), (1, 2)]), ("theta(1,1,1)", [(0, 1), (0, 1), (0, 1)])],
    3: [("triangle", [(0, 1), (1, 2), (2, 0)]), ("bowtie", [(0, 1), (1, 2), (2, 0), (0, 3), (3, 4), (4, 0)]),
        ("theta(2,2,2)", [(0, 2), (2, 1), (0, 3), (3, 1), (0, 4), (4, 1)]), ("double edge", [(0, 1), (0, 1)])],
    4: [("square", [(0, 1), (1, 2), (2, 3), (3, 0)]), ("triangle", [(0, 1), (1, 2), (2, 0)]),
        ("theta(2,3,3)", [(0, 2), (2, 1), (0, 3), (3, 4), (4, 1), (0, 5), (5, 6), (6, 1)])],
}


def random_host(core, nv, N, rng):
    k = 1 + max(max(e) for e in core)
    E = list(core)
    for v in range(k, nv):
        E.append((rng.randrange(v), v))
    while len(E) < N:
        deg = [0] * nv
        for a, b in E:
            deg[a] += 1
            deg[b] += 1
        a = rng.choice([v for v in range(nv) if deg[v] == min(deg)])
        b = rng.choice([v for v in range(nv) if v != a])
        E.append((a, b))
    return E


def run_cases(label, cases, H, rng, use_brute, tot):
    row = {s: 0 for s in STEPS}
    cnt = {"cases": 0, "graphs": 0, "odd_n": 0, "Pf_nz": 0, "Phi_nz": 0, "both_nz": 0, "sharp": 0, "strict": 0,
           "both_eq": 0, "n2a_deg": 0, "n2a_fail": 0, "n2b_deg": 0, "n2b_fail": 0, "oversets": 0}
    t0 = time.time()
    for G, sets_tot, Ss in cases:
        cnt["graphs"] += 1
        cnt["oversets"] += sets_tot
        n = G.ne - G.nv + 1
        for Sp in Ss:
            if n % 2:
                cnt["odd_n"] += 1
                continue
            out, info = check_case(G, Sp, H, rng, use_brute)
            cnt["cases"] += 1
            for s in STEPS:
                row[s] += out[s]
            if not all(out.values()):
                print("  FAIL", label, G.nv, G.edges, Sp, out)
            for k in ("Pf_nz", "Phi_nz", "sharp", "strict"):
                cnt[k] += info[k]
            if info["Pf_nz"] and info["Phi_nz"]:
                cnt["both_nz"] += 1
                if not info["strict"]:
                    cnt["both_eq"] += 1
                    for k in ("n2a_deg", "n2a_fail", "n2b_deg", "n2b_fail"):
                        cnt[k] += info[k]
    print("%s: graphs %d (over-saturated S' %d), (G',S') cases n even %d [n odd, rho=0: %d]; "
          % (label, cnt["graphs"], cnt["oversets"], cnt["cases"], cnt["odd_n"]) +
          " ".join("%s %d/%d" % (s, row[s], cnt["cases"]) for s in STEPS) +
          "; Pf(A')!=0 %d, Phi!=0 %d, both %d (D l = |S'|: %d), min deg Pf = l %d, D l > |S'| %d; "
          "on 'both', D l = |S'|: n2a deg %d/%d, Xi~ non-basic, !=0 %d/%d; n2b deg %d/%d, non-basic, !=0 %d/%d; %.1f s"
          % (cnt["Pf_nz"], cnt["Phi_nz"], cnt["both_nz"], cnt["both_eq"], cnt["sharp"], cnt["strict"],
             cnt["n2a_deg"], cnt["both_eq"], cnt["n2a_fail"], cnt["both_eq"], cnt["n2b_deg"], cnt["both_eq"],
             cnt["n2b_fail"], cnt["both_eq"], time.time() - t0))
    for k in ("cases", "both_nz", "both_eq", "n2a_deg", "n2a_fail", "n2b_deg", "n2b_fail", "graphs"):
        tot[k] += cnt[k]
    for s in STEPS:
        tot[s] += row[s]
    sys.stdout.flush()


def main():
    rng = random.Random(20261214)
    t_start = time.time()
    print("check_V.py  (Lemma lem:V, T = 1; exact at rational points; one point per (G',S'))")
    tot = {s: 0 for s in STEPS}
    tot.update({"cases": 0, "both_nz": 0, "both_eq": 0, "n2a_deg": 0, "n2a_fail": 0, "n2b_deg": 0, "n2b_fail": 0, "graphs": 0})
    # P: pieces of composites
    for (H, n) in [(1, 2), (2, 2)]:
        D = H + 1
        cases = []
        for (nv, E) in bv.composites(D, n):
            for rep in range(2):
                G = bv.random_labelled(nv, E, rng)
                for A in bv.faces(G, D):
                    F = bv.Face(G, A)
                    for X in (F.GA, F.GO):
                        if X.ne - X.nv + 1 > 0 and not bv.locally_admissible(X.nv, X.edges, D):
                            tot_s, Ss = over_sets(X, D, 3, rng)
                            cases.append((X, tot_s, Ss))
        run_cases("P (H,T)=(%d,1) n=%d pieces" % (H, n), cases, H, rng, True, tot)
    # T: all tight non-admissible graphs
    for (H, n) in [(1, 2), (1, 4), (2, 2)]:
        D = H + 1
        cases = []
        nb = 0
        for (nv, E) in enumerate_tight(D, n, admissible=False):
            G = bv.random_labelled(nv, E, rng)
            if has_bridge(G):
                nb += 1
            tot_s, Ss = over_sets(G, D, 3, rng)
            cases.append((G, tot_s, Ss))
        run_cases("T (H,T)=(%d,1) n=%d tight non-admissible (with bridge %d)" % (H, n, nb), cases, H, rng, True, tot)
    # R: random hosts around over-saturated cores
    plan = [(1, [(4, 5), (6, 9), (8, 13), (5, 6), (7, 10)]),
            (2, [(6, 7), (10, 13), (7, 8)]),
            (3, [(8, 9), (9, 10)])]
    for H, sizes in plan:
        D = H + 1
        for name, core in CORES[D]:
            cases = []
            for (nv, N) in sizes:
                kc = 1 + max(max(e) for e in core)
                if nv < kc or N < len(core) + nv - kc:
                    continue
                if (N - nv + 1) % 2:
                    continue
                for _ in range(3):
                    E = random_host(core, nv, N, rng)
                    perm = list(range(nv))
                    rng.shuffle(perm)
                    E2 = [(perm[a], perm[b]) if rng.random() < 0.5 else (perm[b], perm[a]) for a, b in E]
                    order = list(range(N))
                    rng.shuffle(order)
                    G = Graph(nv, [E2[j] for j in order])
                    Sp = tuple(sorted(order.index(j) for j in range(len(core))))
                    cases.append((G, 1, [Sp]))
            run_cases("R (H,T)=(%d,1) core %s, (|V|,N) in %s" % (H, name, sizes), cases, H, rng, False, tot)
    print("total: graphs %d, over-saturated (G',S') cases with n even %d;  " % (tot["graphs"], tot["cases"]) +
          " ".join("%s %d/%d" % (s, tot[s], tot["cases"]) for s in STEPS) +
          ";  Pf(A')!=0 and Phi!=0: %d (D l = |S'|: %d);  on these %d: n2a (A~ = -dM^dM/2) degree bound %d/%d, "
          "non-basic and !=0 %d/%d; n2b (y -> y + delta, no KVL) degree bound %d/%d, non-basic and !=0 %d/%d"
          % (tot["both_nz"], tot["both_eq"], tot["both_eq"], tot["n2a_deg"], tot["both_eq"], tot["n2a_fail"],
             tot["both_eq"], tot["n2b_deg"], tot["both_eq"], tot["n2b_fail"], tot["both_eq"]))
    # n1: saturated S' in admissible graphs
    c_tot = [0] * 8
    for (H, n) in [(1, 2), (1, 4), (2, 2)]:
        D = H + 1
        row = [0] * 8
        for (nv, E) in bv.enumerate_admissible(D, n):
            G = bv.random_labelled(nv, E, rng)
            sat = [S for k in range(1, G.ne + 1) for S in itertools.combinations(range(G.ne), k)
                   if ell_of(G.nv, G.edges, S) >= 1 and D * ell_of(G.nv, G.edges, S) == k - 1]
            pick = [tuple(range(G.ne))] + rng.sample([S for S in sat if len(S) < G.ne], min(2, len(sat) - 1))
            for Sp in pick:
                b, dg, nz, exact, law, wnz, lawnz = check_control(G, Sp, H, rng)
                row[0] += 1
                row[1] += b
                row[2] += dg
                row[3] += nz
                row[4] += nz and exact
                row[5] += law
                row[6] += wnz
                row[7] += lawnz
        print("n1 (H,T)=(%d,1) n=%d admissible, S' saturated (D l = |S'|-1): cases %d, Xi basic %d, deg >= |S'|-1 %d, "
              "Xi != 0 %d, component of S'-degree |S'|-1 != 0 %d; s1 law %d, W != 0 %d, law with W != 0 %d"
              % (H, n, *row))
        for k in range(8):
            c_tot[k] += row[k]
    print("n1 total: cases %d, basic %d, degree %d, Xi != 0 %d, degree |S'|-1 part != 0 %d; "
          "s1 (basis law W' = det(g)^{1-H} W, |det g| = 1) %d, W != 0 %d, law with W != 0 %d" % tuple(c_tot))
    print("runtime %.1f s" % (time.time() - t_start))


if __name__ == "__main__":
    main()
