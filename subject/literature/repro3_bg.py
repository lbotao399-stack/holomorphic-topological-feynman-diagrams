#!/usr/bin/env python3
"""Balduf-Gaiotto 2408.03192v2, Example 19 (MAP row 32).

Graph read from the Example-19 figure (SVG of the arXiv HTML): three directed paths v1 -> v10,
  e1..e5: v1->v2->v3->v4->v5->v10,  e6..e10: v1->v6->v7->v8->v9->v10,  e11..e15: v1->v11->v12->v13->v14->v10;
v_* = v14.  Definitions (App. A, B): I[e][v] = [v = head] - [v = tail] (v != v_*),
M = [[diag(a), I], [-I^T, 0]],  psi^{A,B} = det M(A,B)  (vertex v -> row/column E+v),
X_T = prod_{e in Tbar} (I x)_e,  sum_s Y_{T,s} = sum_{j,k} (-1)^{j+k} psi^{j,k} d_j d_k X_T   ((4.10), L = 2).
Polynomial identities in a_1..a_15 (degree <= 3) are tested exactly at 25 random integer points a_e in [1, 10^9]
(Schwartz-Zippel: false agreement probability <= 3e-9 per point); the linear forms psi^{e,f} (degree L-1 = 1)
are reconstructed exactly from their values at the unit vectors.
"""
import random
import sympy as sp
random.seed(19)

E, NV = 15, 14
edges = [(1, 2), (2, 3), (3, 4), (4, 5), (5, 10),
         (1, 6), (6, 7), (7, 8), (8, 9), (9, 10),
         (1, 11), (11, 12), (12, 13), (13, 14), (14, 10)]
x = sp.symbols('x1:14')
I = sp.Matrix([[(1 if v == h else 0) - (1 if v == t else 0) for v in range(1, NV)] for (t, h) in edges])

def Mat(av):
    return sp.Matrix(sp.BlockMatrix([[sp.diag(*av), I], [-I.T, sp.zeros(NV - 1, NV - 1)]]))

def dod(M, A, B):
    rows = [i for i in range(M.rows) if i not in A]
    cols = [j for j in range(M.cols) if j not in B]
    return M.extract(rows, cols).det(method='bareiss')

def pv(M, i, j):         # vertex Dodgson psi^{v_i, v_j}
    return dod(M, [E + i - 1], [E + j - 1])

def pe(M, e, f):         # edge Dodgson psi^{e, f}
    return dod(M, [e - 1], [f - 1])

def XT(Tbar):
    return sp.expand(sp.Mul(*[sum(I[e - 1, v] * x[v] for v in range(NV - 1)) for e in Tbar]))

def sumY(M, X):
    out = 0
    for j in range(1, NV):
        for k in range(1, NV):
            d = sp.diff(X, x[j - 1], x[k - 1])
            if d != 0:
                out += (-1) ** (j + k) * pv(M, j, k) * d
    return out

def linform(e, f):
    unit = [[1 if i == k else 0 for i in range(E)] for k in range(E)]
    return [pe(Mat(u), e, f) for u in unit]

ok = []
# spanning-tree count: psi(1,..,1) = number of spanning trees of the theta graph (5,5,5) = 75
ntree = dod(Mat([1] * E), [], [])
print("psi(1,...,1) =", ntree, "(theta(5,5,5): 5*5+5*5+5*5 = 75 spanning trees)", ntree == 75)
X1, X2 = XT([2, 8]), XT([10, 15])
print("X_T(e2,e8) =", X1, sp.expand(X1 - (x[2] - x[1]) * (x[7] - x[6])) == 0)
print("X_T(e10,e15) =", X2, sp.expand(X2 - (x[9] - x[8]) * x[9]) == 0)
l28, l1015 = linform(2, 8), linform(10, 15)
print("psi^{e2,e8} coefficients of a1..a15:", l28, l28 == [0] * 10 + [-1] * 5)
print("psi^{e10,e15} coefficients of a1..a15:", l1015, l1015 == [1] * 5 + [0] * 10)
ok += [ntree == 75, l28 == [0] * 10 + [-1] * 5, l1015 == [1] * 5 + [0] * 10]
c = {k: True for k in ['mid', 'a', 'a2', 'b0', 'b', 'b2', 'deg1', 'deg2']}
for trial in range(25):
    av = [random.randint(1, 10 ** 9) for _ in range(E)]
    M = Mat(av)
    Y1, Y2 = sumY(M, X1), sumY(M, X2)
    c['mid'] &= Y1 == -2 * (pv(M, 3, 8) + pv(M, 2, 8) + pv(M, 3, 7) + pv(M, 2, 7))
    c['a'] &= Y1 == 2 * av[1] * av[7] * sum(av[10:15])
    c['a2'] &= Y1 == -2 * av[1] * av[7] * pe(M, 2, 8)
    c['b0'] &= Y2 == 2 * (pv(M, 10, 10) + pv(M, 9, 10))
    c['b'] &= Y2 == 2 * av[9] * av[14] * sum(av[0:5])
    c['b2'] &= Y2 == 2 * av[9] * av[14] * pe(M, 10, 15)
    M2 = Mat([2 * t for t in av])
    c['deg1'] &= pe(M2, 2, 8) == 2 * pe(M, 2, 8) and pe(M2, 10, 15) == 2 * pe(M, 10, 15)
    c['deg2'] &= pv(M2, 3, 8) == 8 * pv(M, 3, 8)
print("row 32a: sum_s Y = -2(psi^{v3,v8}+psi^{v2,v8}+psi^{v3,v7}+psi^{v2,v7})", c['mid'])
print("row 32a: sum_s Y = 2a2a8(a11+a12+a13+a14+a15)", c['a'], "; = -2a2a8 psi^{e2,e8}", c['a2'])
print("row 32b: sum_s Y = 2(psi^{v10,v10}+psi^{v9,v10})", c['b0'])
print("row 32b: sum_s Y = 2a10a15(a1+a2+a3+a4+a5)", c['b'], "; = 2a10a15 psi^{e10,e15}", c['b2'])
print("homogeneity: psi^{e,f} degree 1", c['deg1'], "; psi^{v,w} degree 3", c['deg2'])
ok += list(c.values())
print("checks: graph read from the figure; Dodgson minors of M computed directly (Lemmas 8, 11, 12 not used); 25 random points")
print("notes: intermediate line writes psi^{e3,e8} etc. for vertex indices psi^{v3,v8}; sum index printed Y_{T,j} for Y_{T,s}")
print("RESULT BG Ex19 (row 32):", "PASS" if all(ok) else "FAIL")
