"""s05_vanishing: Lemma graded traces (eq:traces), Theorem square (eq:square), Lemma Pfaffian against one column
(eq:column), Theorem edge dipole (eq:dipole).
Independent method: exact integer/rational exterior algebra (bitmask dicts, vlib), pointwise at random points;
M^{-1} replaced by adj(M) (common factor det M dropped), full forms with K > top degree where feasible;
negative controls for non-vacuity."""
import itertools
import random
import sys
import time
from fractions import Fraction as Fr

sys.path.insert(0, __file__.rsplit("/", 1)[0])
import vlib as L

rng = random.Random(20261214)
T0 = time.time()


def log(*a):
    print(*a, flush=True)


def rand_posdef(n):
    while True:
        R = [[rng.randint(-3, 3) for _ in range(n)] for _ in range(n)]
        M = [[sum(R[i][k] * R[j][k] for k in range(n)) + (2 if i == j else 0) for j in range(n)] for i in range(n)]
        if L.det_int(M) > 0:
            return M


def rand_sym(n, a=3):
    S = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i, n):
            S[i][j] = S[j][i] = rng.randint(-a, a)
    return S


def random_family(n, K):
    """point M0 and dM = sum_k dt_k M_k (generic symmetric)."""
    M0 = rand_posdef(n)
    Ms = [rand_sym(n) for _ in range(K)]
    dM = [[{1 << k: Ms[k][a][b] for k in range(K) if Ms[k][a][b]} for b in range(n)] for a in range(n)]
    return M0, dM


def fmatmul(X, Y):
    n, m, p = len(X), len(Y), len(Y[0])
    Z = [[{} for _ in range(p)] for _ in range(n)]
    for i in range(n):
        for j in range(p):
            acc = {}
            for k in range(m):
                if X[i][k] and Y[k][j]:
                    acc = L.fadd(acc, L.wedge(X[i][k], Y[k][j]))
            Z[i][j] = acc
    return Z


def scal_fmat(S, X):
    """scalar matrix times form matrix."""
    n, m = len(S), len(X[0])
    Z = [[{} for _ in range(m)] for _ in range(n)]
    for i in range(n):
        for j in range(m):
            acc = {}
            for k in range(len(X)):
                if S[i][k]:
                    acc = L.fadd(acc, L.fscale(X[k][j], S[i][k]))
            Z[i][j] = acc
    return Z


def ftrace(X):
    acc = {}
    for i in range(len(X)):
        acc = L.fadd(acc, X[i][i])
    return acc


def fdet_even(Y):
    """determinant of a matrix of even (commuting) forms, Laplace along rows with memo."""
    n = len(Y)
    memo = {}

    def rec(row, cols):
        if row == n:
            return {0: 1}
        key = (row, cols)
        if key in memo:
            return memo[key]
        acc = {}
        free = [c for c in range(n) if not cols >> c & 1]
        for pos, c in enumerate(free):
            if Y[row][c]:
                acc = L.fadd(acc, L.wedge(Y[row][c], rec(row + 1, cols | 1 << c)), (-1) ** pos)
        memo[key] = acc
        return acc
    return rec(0, 0)


def part_traces():
    log("== Lemma graded traces: X = M^-1 dM (integer form adj(M) dM), random symmetric families")
    for n in range(2, 7):
        K = 2 * n + (1 if n <= 4 else 0)
        t = time.time()
        M0, dM = random_family(n, K)
        Xp = scal_fmat(L.adjugate_int(M0), dM)      # det(M0) * X
        Yp = fmatmul(Xp, Xp)                          # det^2 * Y
        trX = {}
        Pk = Xp
        res_even, res_odd = [], []
        for k in range(2, 2 * n + 1):
            Pk = fmatmul(Pk, Xp)
            tr = ftrace(Pk)
            if k % 2 == 0:
                res_even.append(len(tr))
            else:
                res_odd.append(len(tr))
        Yk = Yp
        resY = [len(ftrace(Yk))]
        for j in range(2, n + 1):
            Yk = fmatmul(Yk, Yp)
            resY.append(len(ftrace(Yk)))
        dY = fdet_even(Yp)
        nzY = sum(len(Yp[a][b]) > 0 for a in range(n) for b in range(n))
        # control: a generic (non-X^2) matrix of 2-forms has det != 0
        Zc = [[{(1 << rng.randrange(K)) | (1 << rng.randrange(K)): rng.randint(1, 5)} for _ in range(n)] for _ in range(n)]
        Zc = [[{k: v for k, v in z.items() if bin(k).count('1') == 2} for z in row] for row in Zc]
        Zfull = [[L.wedge(L.oneform([rng.randint(-2, 2) for _ in range(K)]), L.oneform([rng.randint(-2, 2) for _ in range(K)]))
                  for _ in range(n)] for _ in range(n)]
        ctrl = len(fdet_even(Zfull))
        log(f"n={n} K={K}: nonzero comps of tr X^(2j), j=1..{n}: {res_even[:n]}; tr X^(odd 3..): {res_odd[:n]}; "
            f"tr Y^j j=1..{n}: {resY}; det Y comps {len(dY)}; Y entries nonzero {nzY}/{n*n}; "
            f"control det(generic 2-form matrix) comps {ctrl}; {time.time()-t:.1f}s")


def pf_and_det(Atil):
    pf = L.pfaff(Atil)
    return pf


def part_square():
    log("== Theorem square: Pf(A)^Pf(A)=0 (n even), Pf(A)=0 and det(A)=0 (n odd); A ~ dM adj(M) dM")
    for n in range(1, 7):
        K = 2 * n + 1
        t = time.time()
        M0, dM = random_family(n, K)
        adj = L.adjugate_int(M0)
        At = fmatmul(fmatmul(dM, [[{0: adj[a][b]} if adj[a][b] else {} for b in range(n)] for a in range(n)]), dM)
        anti = all(L.fadd(At[a][b], At[b][a]) == {} for a in range(n) for b in range(n))
        pf = L.pfaff(At)
        sq = L.wedge(pf, pf)
        dA = fdet_even(At)
        pf2 = L.fadd(L.wedge(pf, pf), dA, -1)
        log(f"n={n} K={K}: A antisymmetric {anti}; Pf comps {len(pf)}; Pf^Pf comps {len(sq)}; det A comps {len(dA)}; "
            f"Pf^2-det comps {len(pf2)}; {time.time()-t:.1f}s")
        if n % 2 == 0 and n <= 4:
            # control: generic antisymmetric matrix of 2-forms (not of the form dM M^-1 dM)
            R = [[{} for _ in range(n)] for _ in range(n)]
            for a in range(n):
                for b in range(a + 1, n):
                    f = L.fadd(L.wedge(L.oneform([rng.randint(-2, 2) for _ in range(K)]), L.oneform([rng.randint(-2, 2) for _ in range(K)])),
                               L.wedge(L.oneform([rng.randint(-2, 2) for _ in range(K)]), L.oneform([rng.randint(-2, 2) for _ in range(K)])))
                    R[a][b] = f
                    R[b][a] = L.fscale(f, -1)
            pr = L.pfaff(R)
            log(f"   control n={n}: generic antisymmetric 2-form matrix: Pf^Pf comps {len(L.wedge(pr, pr))}; "
                f"Pf^2 - det comps {len(L.fadd(L.wedge(pr, pr), fdet_even(R), -1))} (expect 0)")


def random_graph(n, N, multi=True):
    nv = N - n + 1
    while True:
        edges = []
        for v in range(1, nv):
            u = rng.randrange(v)
            edges.append((u, v) if rng.random() < 0.5 else (v, u))
        pairs = set(frozenset(e) for e in edges)
        while len(edges) < N:
            a, b = rng.sample(range(nv), 2)
            if not multi and frozenset((a, b)) in pairs:
                continue
            pairs.add(frozenset((a, b)))
            edges.append((a, b))
        perm = list(range(nv))
        rng.shuffle(perm)
        edges = [(perm[a], perm[b]) for a, b in edges]
        rng.shuffle(edges)
        return L.Graph(nv, edges, root=rng.randrange(nv))


def part_square_graphs():
    log("== Theorem square on graph families M = C t C^T (random graphs, random integer t)")
    for n, N in [(2, 4), (2, 5), (2, 6), (3, 7), (4, 8), (4, 9), (4, 10), (5, 11), (6, 12), (6, 13)]:
        for attempt in range(200):
            G = random_graph(n, N)
            C = G.cycle_matrix()
            tt = [rng.randint(1, 9) for _ in range(N)]
            M = [[sum(C[r][e] * tt[e] * C[s][e] for e in range(N)) for s in range(n)] for r in range(n)]
            dM = [[L.oneform([C[r][e] * C[s][e] for e in range(N)]) for s in range(n)] for r in range(n)]
            adj = L.adjugate_int(M)
            At = fmatmul(fmatmul(dM, [[{0: adj[a][b]} if adj[a][b] else {} for b in range(n)] for a in range(n)]), dM)
            pf = L.pfaff(At)
            if pf or n % 2:
                break
        sq = L.wedge(pf, pf) if pf else {}
        dA = fdet_even(At)
        log(f"graph n={n} N={N} (attempt {attempt+1}): Pf comps {len(pf)}; Pf^Pf comps {len(sq)}; det A comps {len(dA)}")


def part_column():
    log("== Lemma Pfaffian against one column: Pf(A) ^ wedge_{r!=c} (dM w)_r = 0, w = M^-1 e_c")
    for n in (2, 4, 6):
        for K in (2 * n - 1, 2 * n, 2 * n + 1):
            if n == 6 and K == 2 * n + 1:
                continue
            t = time.time()
            M0, dM = random_family(n, K)
            adj = L.adjugate_int(M0)
            At = fmatmul(fmatmul(dM, [[{0: adj[a][b]} if adj[a][b] else {} for b in range(n)] for a in range(n)]), dM)
            pf = L.pfaff(At)
            zero = 0
            ctrl_v = ctrl_nopf = 0
            for c in range(n):
                w = [adj[b][c] for b in range(n)]         # det(M) * M^-1 e_c
                cols = [{} for _ in range(n)]
                for r in range(n):
                    acc = {}
                    for b in range(n):
                        acc = L.fadd(acc, L.fscale(dM[r][b], w[b]))
                    cols[r] = acc
                prod = L.wedge_all([cols[r] for r in range(n) if r != c])
                res = L.wedge(pf, prod)
                zero += (res == {})
                ctrl_nopf += (prod != {})
                v = [rng.randint(-5, 5) for _ in range(n)]
                cv = []
                for r in range(n):
                    acc = {}
                    for b in range(n):
                        acc = L.fadd(acc, L.fscale(dM[r][b], v[b]))
                    cv.append(acc)
                ctrl_v += (L.wedge(pf, L.wedge_all([cv[r] for r in range(n) if r != c])) != {})
            log(f"n={n} K={K}: columns c with Pf^prod = 0: {zero}/{n}; control random v (expect nonzero): {ctrl_v}/{n}; "
                f"prod alone nonzero: {ctrl_nopf}/{n}; Pf comps {len(pf)}; {time.time()-t:.1f}s")


def is_bridge(G, e0):
    par = list(range(G.nv))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]
            x = par[x]
        return x
    for e, (a, b) in enumerate(G.edges):
        if e != e0:
            par[f(a)] = f(b)
    a, b = G.edges[e0]
    return f(a) != f(b)


def sources(G, H, dipole=None):
    """balanced sources on all vertices, returned on non-root vertices; component 0 a dipole if given."""
    lam = [[Fr(0)] * H for _ in range(G.nv)]
    for i in range(H):
        if i == 0 and dipole is not None:
            a, b = dipole
            lam[a][0] += 1
            lam[b][0] -= 1
        else:
            col = [Fr(rng.randint(-9, 9)) for _ in range(G.nv - 1)]
            col.append(-sum(col))
            for v in range(G.nv):
                lam[v][i] = col[v]
    return [lam[v] for v in G.nonroot]


def sparse_proper(nv, edges, D):
    """(D-1)|I_S| <= D|V_S| - D - 1 for every proper vertex subset S with edges (numpy bitmask test)."""
    import numpy as np
    S = np.arange(1 << nv, dtype=np.int64)
    pc = np.zeros(1 << nv, dtype=np.int64)
    for v in range(nv):
        pc += (S >> v) & 1
    cnt = np.zeros(1 << nv, dtype=np.int64)
    for a, b in edges:
        cnt += ((S >> a) & 1) & ((S >> b) & 1)
    bad = (cnt > 0) & ((D - 1) * cnt > D * pc - D - 1)
    bad[(1 << nv) - 1] = False
    return not bad.any()


def cycle_plus_chords(n, N, D):
    nv = N - n + 1
    for _ in range(20000):
        perm = list(range(nv))
        rng.shuffle(perm)
        edges = [(perm[i], perm[(i + 1) % nv]) for i in range(nv)]
        pairs = {frozenset(e) for e in edges}
        ok = True
        while len(edges) < N:
            a, b = rng.sample(range(nv), 2)
            if frozenset((a, b)) in pairs:
                continue
            pairs.add(frozenset((a, b)))
            edges.append((a, b))
        if not sparse_proper(nv, edges, D):
            continue
        edges = [(a, b) if rng.random() < 0.5 else (b, a) for a, b in edges]
        rng.shuffle(edges)
        return L.Graph(nv, edges, root=rng.randrange(nv))
    raise RuntimeError("no graph")


def part_dipole():
    log("== Theorem edge dipole: T=1, kappa=0, n even, lambda^1 dipole on a non-bridge edge => Omega = 0 (all components)")
    log("   graphs: Hamiltonian cycle + chords, simple, proper-subset count (D-1)|I_S|<=D|V_S|-D-1 with D=H+1; "
        "kept only if the generic-lambda control Omega != 0; dipole placed on every non-bridge edge")
    cases = [(2, 1, 5, 4), (2, 1, 6, 4), (2, 1, 8, 3), (2, 2, 7, 4), (2, 2, 8, 3), (2, 2, 9, 2), (2, 3, 9, 3), (2, 3, 10, 2),
             (4, 1, 9, 3), (4, 1, 10, 3), (4, 1, 11, 2), (4, 2, 13, 2), (4, 2, 14, 1), (4, 3, 17, 1),
             (6, 1, 13, 2), (6, 1, 14, 1), (6, 2, 19, 1)]
    for n, H, N, reps in cases:
        reps = 3 * reps if N <= 17 else 2
        t = time.time()
        tested = zero = 0
        ctrl_T0 = 0
        nonadj_zero = nonadj = 0
        comps = []
        attempts = 0
        for _ in range(reps):
            while True:
                attempts += 1
                G = cycle_plus_chords(n, N, H + 1)
                tt = [Fr(rng.randint(1, 12), rng.randint(1, 4)) for _ in range(N)]
                W2, _ = L.kernel_form(G, tt, H, 1, lam=sources(G, H))
                if W2 != {} or attempts > 60:
                    break
            if W2 == {}:
                log(f"n={n} H={H} N={N}: no graph with nonzero generic control after {attempts} attempts")
                break
            comps.append(len(W2))
            for e0 in range(N):
                if is_bridge(G, e0):
                    continue
                W, net = L.kernel_form(G, tt, H, 1, lam=sources(G, H, dipole=G.edges[e0]))
                tested += 1
                zero += (W == {})
                if e0 == 0:
                    W3, _ = L.kernel_form(G, tt, H, 0, lam=sources(G, H, dipole=G.edges[e0]))
                    ctrl_T0 += (W3 != {})
            adjp = {frozenset(e) for e in G.edges}
            na = [(a, b) for a, b in itertools.combinations(range(G.nv), 2) if frozenset((a, b)) not in adjp]
            if na and N <= 14:
                a, b = rng.choice(na)
                W4, _ = L.kernel_form(G, tt, H, 1, lam=sources(G, H, dipole=(a, b)))
                nonadj += 1
                nonadj_zero += (W4 == {})
        log(f"n={n} H={H} N={N} (deg Omega={n*(H+1)}): {len(comps)} graphs ({attempts} sampled); edge dipole Omega=0: {zero}/{tested}; "
            f"generic-lambda control comps {comps}; T=0 dipole nonzero {ctrl_T0}/{len(comps)}; "
            f"exploratory non-adjacent dipole Omega=0: {nonadj_zero}/{nonadj}; {time.time()-t:.1f}s")


if __name__ == "__main__":
    which = sys.argv[1:] or ["traces", "square", "squareg", "column", "dipole"]
    if "traces" in which:
        part_traces()
    if "square" in which:
        part_square()
    if "squareg" in which:
        part_square_graphs()
    if "column" in which:
        part_column()
    if "dipole" in which:
        part_dipole()
    log(f"total {time.time()-T0:.1f}s")
