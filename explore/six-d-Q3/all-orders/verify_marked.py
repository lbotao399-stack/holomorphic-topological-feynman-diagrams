r"""Independent check of Lemma lem:6d-marked (proof in all_orders_gaps.tex):
    (-1)^n U^{-3} E_j = sigma_T (-1)^j det[ d y_{c,mu} / d t_e ]_{(c,mu) c-major, e != j}.
No code of the project is used.  Random labelling, orientation, edge order, spanning tree, t, sources.
  A (n <= GRASS): E_j by a genuine Grassmann expansion of  /\_{e} omega_e  (omega_e = iota_{y_e} vol(dy_e), e != j;
     omega_j = vol(dy_j)), coefficient of /\_v dx_{v,1}dx_{v,2}dx_{v,3}; exact rationals; J by sympy differentiation.
  B (all n <= NMAX, every rooted class): mod p.  iota_y vol = (u.dy)^(w.dy) with u = y x r, w = (y x u)/(u.u)
     (u x w = y), E_j = det of the 3N x 3N row matrix; J by dual-number differentiation of the grounded solve;
     U = det(C_T t C_T^T).
usage: python3 verify_marked.py SEED NMAX GRASS"""
import sys, random, itertools
from fractions import Fraction
import numpy as np
import networkx as nx
from networkx.algorithms import isomorphism as iso
import sympy as sp

P = (1 << 61) - 1


def reps(n):
    N = 2*n+1; r = N; nbits = N+1
    masks = np.arange(1 << nbits, dtype=np.int64)
    pop = np.array([bin(m).count('1') for m in range(1 << nbits)])
    out, nm = [], iso.categorical_node_match('r', 0)
    for T in nx.nonisomorphic_trees(N):
        deg = dict(T.degree())
        for M in itertools.combinations(range(N), n+1):
            if any(deg[v] + (v in M) > 3 for v in range(N)): continue
            edges = list(T.edges()) + [(v, r) for v in M]
            cnt = np.zeros(1 << nbits, dtype=np.int64)
            for a, b in edges: cnt += ((masks >> a) & 1) & ((masks >> b) & 1)
            if np.any((pop >= 2) & (2*cnt > 3*pop-4)): continue
            G = nx.Graph(edges)
            for v in G: G.nodes[v]['r'] = int(v == r)
            h = nx.weisfeiler_lehman_graph_hash(G, node_attr='r', iterations=5)
            if not any(h2 == h and nx.is_isomorphic(G, H, node_match=nm) for h2, H in out): out.append((h, G))
    return [list(G.edges()) for _, G in out]


def perm_sign(seq):
    s = 1
    for i in range(len(seq)):
        for j in range(i+1, len(seq)):
            if seq[i] > seq[j]: s = -s
    return s


def randomize(n, edges, rng):
    N = 2*n+1; r = N
    pi = list(range(N)); rng.shuffle(pi); lab = pi + [r]
    ed = [(lab[a], lab[b]) for a, b in edges]
    ed = [(b, a) if rng.random() < .5 else (a, b) for a, b in ed]
    rng.shuffle(ed)
    deg = [sum(v in e for e in ed) for v in range(N)]
    lam = [[rng.randrange(-6, 7) for _ in range(3)] if deg[v] == 2 else [0, 0, 0] for v in range(N)]
    t = [rng.randrange(1, 20) for _ in ed]
    Gf = nx.MultiGraph(); Gf.add_nodes_from(range(N+1))
    for i, (a, b) in enumerate(ed): Gf.add_edge(a, b, key=i, w=rng.random())
    tree = sorted(k for a, b, k in nx.minimum_spanning_edges(Gf, weight='w', keys=True, data=False))
    return ed, lam, t, tree


def cycle_matrix(B, tree, cot, n, E):
    BT = sp.Matrix([B[e] for e in tree])
    X = -sp.Matrix([B[c] for c in cot]) * BT.inv()
    Cm = sp.zeros(n, E)
    for i, c in enumerate(cot):
        Cm[i, c] = 1
        for k, e in enumerate(tree): Cm[i, e] = X[i, k]
    assert (Cm * sp.Matrix(B)).is_zero_matrix
    return Cm, perm_sign(tree + cot) * int(BT.det())


# ---------------- mod p -----------------
def inv(a): return pow(a % P, P-2, P)

def det_mod(M):
    M = [row[:] for row in M]; n = len(M); d = 1
    for c in range(n):
        piv = next((r for r in range(c, n) if M[r][c] % P), None)
        if piv is None: return 0
        if piv != c: M[c], M[piv] = M[piv], M[c]; d = -d
        d = d * M[c][c] % P; ic = inv(M[c][c])
        for r in range(c+1, n):
            f = M[r][c] * ic % P
            if f:
                for k in range(c, n): M[r][k] = (M[r][k] - f*M[c][k]) % P
    return d % P

def solve_mod(A, b):
    n = len(A)
    M = [A[i][:] + b[i][:] for i in range(n)]
    for c in range(n):
        piv = next(r for r in range(c, n) if M[r][c] % P)
        M[c], M[piv] = M[piv], M[c]
        ic = inv(M[c][c]); M[c] = [x*ic % P for x in M[c]]
        for r in range(n):
            if r != c and M[r][c]:
                f = M[r][c]; M[r] = [(x - f*y) % P for x, y in zip(M[r], M[c])]
    return [row[n:] for row in M]


def check_modp(n, edges, rng):
    N = 2*n+1; E = len(edges)
    ed, lam, t, tree = randomize(n, edges, rng)
    B = [[int(a == v) - int(b == v) for v in range(N)] for a, b in ed]
    cot = [e for e in range(E) if e not in tree]
    Cm, sigma = cycle_matrix(B, tree, cot, n, E)
    U = int((Cm * sp.diag(*t) * Cm.T).det()) % P
    it = [inv(x) for x in t]
    L0 = [[sum(B[e][v]*it[e]*B[e][w] for e in range(E)) % P for w in range(N)] for v in range(N)]
    phi0 = solve_mod(L0, [[x % P for x in row] for row in lam])
    V0 = [[sum(B[e][v]*phi0[v][m] for v in range(N)) % P for m in range(3)] for e in range(E)]
    Y = [[it[e]*V0[e][m] % P for m in range(3)] for e in range(E)]
    J = [[0]*E for _ in range(3*n)]
    for e in range(E):      # dual number t -> t + delta e_e
        dit = [(-int(k == e))*it[k]*it[k] % P for k in range(E)]
        L1 = [[sum(B[k][v]*dit[k]*B[k][w] for k in range(E)) % P for w in range(N)] for v in range(N)]
        rhs = [[(-sum(L1[v][w]*phi0[w][m] for w in range(N))) % P for m in range(3)] for v in range(N)]
        phi1 = solve_mod(L0, rhs)
        for s, c in enumerate(cot):
            for m in range(3):
                J[3*s+m][e] = (dit[c]*V0[c][m] + it[c]*sum(B[c][v]*phi1[v][m] for v in range(N))) % P
    rr = [rng.randrange(1, 1000) for _ in range(3)]
    def cross(a, b): return [(a[1]*b[2]-a[2]*b[1]) % P, (a[2]*b[0]-a[0]*b[2]) % P, (a[0]*b[1]-a[1]*b[0]) % P]
    ok = True
    for j in range(E):
        rows = []; zero = False
        for e in range(E):
            if e == j:
                for m in range(3): rows.append([B[e][v]*int(mm == m) % P for v in range(N) for mm in range(3)])
            else:
                y = Y[e]
                if not any(y): zero = True; break
                u = cross(y, rr); uu = sum(x*x for x in u) % P
                assert uu
                w = [x*inv(uu) % P for x in cross(y, u)]
                assert cross(u, w) == y
                for vec in (u, w): rows.append([B[e][v]*vec[mm] % P for v in range(N) for mm in range(3)])
        Ej = 0 if zero else det_mod(rows)
        lhs = (-1)**n * Ej * inv(pow(U, 3, P)) % P
        rhs = sigma * (-1)**j * det_mod([[J[i][e] for e in range(E) if e != j] for i in range(3*n)]) % P
        if lhs != rhs: ok = False; print('MISMATCH (mod p) n', n, 'j', j)
    return ok


# ---------------- exact Grassmann -----------------
def wedge1(F, lin):
    out = {}
    for m, c in F.items():
        for g, a in lin.items():
            if (m >> g) & 1: continue
            k = bin(m >> (g+1)).count('1'); nm = m | (1 << g)
            out[nm] = out.get(nm, 0) + (-a*c if k % 2 else a*c)
    return {m: c for m, c in out.items() if c != 0}


def check_grassmann(n, edges, rng):
    N = 2*n+1; E = len(edges)
    ed, lam, tv, tree = randomize(n, edges, rng)
    Bl = [[int(a == v) - int(b == v) for v in range(N)] for a, b in ed]
    B = sp.Matrix(Bl)
    tsym = sp.symbols('t0:%d' % E, positive=True); tval = [sp.Integer(x) for x in tv]
    lamM = sp.Matrix(lam)
    Ti = sp.diag(*[1/x for x in tsym]); Ysym = Ti*B*(B.T*Ti*B).inv()*lamM
    subs = dict(zip(tsym, tval))
    Tv = sp.diag(*[1/x for x in tval]); Lv = B.T*Tv*B; Yv = Tv*B*Lv.inv()*lamM
    Y = [[Fraction(int(sp.Rational(Yv[e, m]).p), int(sp.Rational(Yv[e, m]).q)) for m in range(3)] for e in range(E)]
    cot = [e for e in range(E) if e not in tree]
    Cm, sigma = cycle_matrix(Bl, tree, cot, n, E)
    U = (Cm*sp.diag(*tval)*Cm.T).det()
    assert U == Lv.det()*sp.prod(tval)
    J = sp.Matrix([[sp.diff(Ysym[c, m], tsym[e]) for e in range(E)] for c in cot for m in range(3)]).subs(subs)
    dy = [[{3*v + m: int(B[e, v]) for v in range(N) if B[e, v] != 0} for m in range(3)] for e in range(E)]
    full = (1 << (3*N)) - 1; ok = True
    for j in range(E):
        F = {0: Fraction(1)}
        for e in range(E):
            if e == j:
                for m in range(3): F = wedge1(F, dy[e][m])
            else:
                y = Y[e]; acc = {}
                for coef, p, q in ((y[0], 1, 2), (-y[1], 0, 2), (y[2], 0, 1)):
                    if coef == 0: continue
                    for m, c in wedge1(wedge1({m: c*coef for m, c in F.items()}, dy[e][p]), dy[e][q]).items():
                        acc[m] = acc.get(m, 0) + c
                F = {m: c for m, c in acc.items() if c != 0}
        Ej = F.get(full, 0)
        lhs = (-1)**n * sp.Rational(Ej.numerator, Ej.denominator) / U**3
        rhs = sigma * (-1)**j * J[:, [e for e in range(E) if e != j]].det()
        if sp.simplify(lhs - rhs) != 0: ok = False; print('MISMATCH (exact) n', n, 'j', j, lhs, rhs)
    return ok


if __name__ == '__main__':
    seed, nmax, grass = (int(a) for a in sys.argv[1:4])
    rng = random.Random(seed)
    for n in range(1, nmax+1):
        R = reps(n)
        g = sum(check_grassmann(n, e, rng) for e in R) if n <= grass else None
        m = sum(check_modp(n, e, rng) for e in R)
        print(f'n={n}: classes {len(R)}, heat marks {len(R)*(3*n+1)}; exact Grassmann agree on '
              f'{g if g is not None else "-"} graphs; mod-p cross-product agree on {m} graphs', flush=True)
