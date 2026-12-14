"""Run: python3 subject/foundations/checks/pfaffian_column.py
Exact check: M(t)=M0+sum_k t_k M_k generic symmetric n x n; A=-1/2 dM M^-1 dM;
Pf(A) ^ prod_{r!=c} (dM M^-1 e_c)_r = 0 at a rational point; control: e_c -> generic t-independent v
replaced by t-dependent vector (should be nonzero)."""
import random, itertools, sys
from fractions import Fraction as Fr
rng = random.Random(5)
def wedge(a, b):
    out = {}
    for ka, va in a.items():
        for kb, vb in b.items():
            if set(ka) & set(kb): continue
            m = ka + kb
            inv = sum(1 for i in range(len(m)) for j in range(i+1, len(m)) if m[i] > m[j])
            k = tuple(sorted(m)); out[k] = out.get(k, 0) + (-1)**inv * va * vb
    return {k: v for k, v in out.items() if v != 0}
def add(a, b, s=1):
    out = dict(a)
    for k, v in b.items(): out[k] = out.get(k, 0) + s*v
    return {k: v for k, v in out.items() if v != 0}
def inv(M):
    n = len(M); A = [row[:] + [Fr(int(i == j)) for j in range(n)] for i, row in enumerate(M)]
    for c in range(n):
        p = next(r for r in range(c, n) if A[r][c] != 0); A[c], A[p] = A[p], A[c]
        pv = A[c][c]; A[c] = [x/pv for x in A[c]]
        for r in range(n):
            if r != c and A[r][c] != 0:
                f = A[r][c]; A[r] = [x - f*y for x, y in zip(A[r], A[c])]
    return [row[n:] for row in A]
def mm(X, Y): return [[sum(X[i][k]*Y[k][j] for k in range(len(Y))) for j in range(len(Y[0]))] for i in range(len(X))]
def sym(n): 
    S = [[Fr(rng.randint(-5, 5)) for _ in range(n)] for _ in range(n)]
    return [[S[i][j] + S[j][i] for j in range(n)] for i in range(n)]
def pf(A, idx):
    if not idx: return {(): Fr(1)}
    i = idx[0]; out = {}
    for pos, j in enumerate(idx[1:]):
        rest = [k for k in idx[1:] if k != j]
        out = add(out, wedge(A[i][j], pf(A, rest)), (-1)**pos)
    return out
def check(n, K, control=False):
    Ms = [sym(n) for _ in range(K)]
    M0 = sym(n); M0 = [[M0[i][j] + (40 if i == j else 0) for j in range(n)] for i in range(n)]
    t = [Fr(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(K)]
    M = [[M0[i][j] + sum(t[k]*Ms[k][i][j] for k in range(K)) for j in range(n)] for i in range(n)]
    Mi = inv(M)
    P = [mm(mm(Ms[k], Mi), Ms[l]) for k in range(K) for l in range(K)]
    A = [[{} for _ in range(n)] for _ in range(n)]
    for r in range(n):
        for s in range(n):
            f = {}
            for k in range(K):
                for l in range(K):
                    if k == l: continue
                    key = (min(k, l), max(k, l)); sg = 1 if k < l else -1
                    f[key] = f.get(key, 0) + sg * Fr(-1, 2) * P[k*K+l][r][s]
            A[r][s] = {kk: v for kk, v in f.items() if v != 0}
    c = n - 1
    if control:   # v = e_c + t_0 e_0: t-dependent, d v contributes nothing to dM v but v is not constant
        v = [Fr(0)]*n; v[c] = Fr(1); v[0] = t[0]
    else:
        v = [Fr(0)]*n; v[c] = Fr(1)
    w = [sum(Mi[i][j]*v[j] for j in range(n)) for i in range(n)]
    form = pf(A, list(range(n)))
    for r in range(n):
        if r == c: continue
        one = {(k,): sum(Ms[k][r][j]*w[j] for j in range(n)) for k in range(K)}
        form = wedge(form, {kk: x for kk, x in one.items() if x != 0})
    return len(form), sum(abs(x) for x in form.values())
for n, K in ((2, 4), (4, 8), (6, 12)):
    print(f"n={n}, {K} variables: lemma nonzero components {check(n, K)[0]}; "
          f"control (v=e_c+t_0e_0, not a constant vector in the derivation) nonzero components {check(n, K, True)[0]}", flush=True)
