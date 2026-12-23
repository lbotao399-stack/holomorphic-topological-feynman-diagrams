"""Exact transition calculation for a punctured two-parameter cubic family."""

from collections import defaultdict
from functools import cache
from math import comb, factorial

from flint import fmpq as Q
from flint import fmpq_mat as Matrix


def mul(*args):
    out = {(0, 0, 0, 0): 1}
    for arg in args:
        f = defaultdict(int)
        for u, c in out.items():
            for v, t in arg.items():
                f[tuple(i + j for i, j in zip(u, v))] += c * t
        out = f
    return out


def add(*args):
    out = defaultdict(int)
    for h in args:
        for u, c in h.items():
            out[u] += c
    return {u: c for u, c in out.items() if c}


def scale(h, t):
    return {u: c * t for u, c in h.items() if c * t}


# Keys give the exponents of z,y,a,b. The omitted t exponent follows by weight.
Hyy = {(0, 1, 1, 0): 6, (0, 0, 0, 1): 2}
Hyt = {(0, 1, 0, 1): 2}
Htt = {(0, 0, 0, 0): 6}
Zy = {(1, 0, 0, 0): 1, (0, 2, 1, 0): 3, (0, 1, 0, 1): 2}
Zt = {(0, 2, 0, 1): 1, (0, 0, 0, 0): 3}
Z = {(1, 1, 0, 0): 1, (0, 3, 1, 0): 1, (0, 2, 0, 1): 1, (0, 0, 0, 0): 1}
M = add(mul(Hyy, Htt), scale(mul(Hyt, Hyt), -1))
N = add(mul(Htt, Zy, Zy), scale(mul(Hyt, Zy, Zt), -2), mul(Hyy, Zt, Zt))


@cache
def H(r):
    return {
        (3 * j + 2 * k, j, k): comb(r, j) * comb(r - j, k)
        for j in range(r + 1)
        for k in range(r - j + 1)
    }


def block(n, p, r, q=None, l=None):
    F = [{} for _ in range(4)]
    if q is None:
        R = {(p, 0, 0, 0): 1}
        F[0] = mul(R, *[Z] * r)
        for g in (1, 2):
            if r:
                F[g] = scale(mul(R, {(0, g, 0, 0): 1}, *[Z] * (r - 1)), r)
        if r >= 2:
            F[3] = scale(mul(R, M, *[Z] * (r - 2)), 6 * r * (r - 1))
        if r >= 3:
            F[3] = add(
                F[3], scale(mul(R, N, *[Z] * (r - 3)), 2 * r * (r - 1) * (r - 2))
            )
    W = [{} for _ in range(4)]
    steps = p + r if q is None else q + 1
    shift = (0, 1, 1, 4)
    for s in range(steps - 1, -1, -1):
        L = [defaultdict(int) for _ in range(4)]
        if q is not None:
            for g in (0, 1, 2):
                b = q - s - int(g != 0)
                W[g] = {}
                if b < 0:
                    continue
                c = Q(factorial(q) * factorial(l), factorial(l + s + 1) * factorial(b))
                for (i, j, k), v in H(b).items():
                    W[g][i + g + l + s + 1, j, k] = v * c
        for e in range(4):
            for (h, i, j, k), v in F[e].items():
                if h == s + 1:
                    L[e][i, j, k] += v * h
            for (i, j, k), v in W[e].items():
                t = n - 2 * s - 1 - i - shift[e]
                assert t >= 0
                L[e][i + 2, j + 1, k] += 3 * t * v
                L[e][i + 1, j, k + 1] += (2 * t - i) * v
                if i:
                    L[e][i - 1, j, k] += -3 * i * v
                if not e:
                    for g in (1, 2):
                        L[g][i + g - 1, j, k] += (g * t - (2 - g) * i) * v
                    L[3][i, j + 1, k] += 12 * t * (t - 1) * (t - 2) * v
                    if i:
                        L[3][i - 1, j, k + 1] += -12 * i * t * (t - 1) * v
                    if i >= 3:
                        L[3][i - 3, j, k] += -12 * i * (i - 1) * (i - 2) * v
        if s:
            W = [
                {
                    (i, j, k): -Q(v) / (n - 2 * s - i - shift[e] + 1)
                    for (i, j, k), v in f.items()
                    if v
                }
                for e, f in enumerate(L)
            ]
    return [add(f) for f in L]


@cache
def cols(n):
    out = []
    for r in range(1, (n + 2) // 3 + 1):
        if (n + 2 - 3 * r) % 2:
            continue
        p = (n + 2 - 3 * r) // 2
        if p + 2 * r >= 4:
            out.append((1 - p, block(n, p, r)))
    if n % 2 == 0 and n >= 4:
        p = n // 2 - 1
        out.append((-p - 1, block(n, p + 2, 0)))
    for q in range((n - 2) // 3 + 1):
        l = n - 2 - 3 * q
        out.append((l, block(n, 0, 0, q, l)))
    for d, L in out:
        for shift, h in zip((0, 1, 2, -2), L):
            assert all(i - d - shift == 3 * j + 2 * k for i, j, k in h)
    return out


def terms(d):
    return [(j, (d - 3 * j) // 2) for j in range(d // 3 + 1) if (d - j) % 2 == 0]


@cache
def src(n, d):
    return [(i, j, k) for i in range(n + 1) for j, k in terms(d - i)]


@cache
def tgt(n, d):
    return [(i, j, k) for i, (b, _) in enumerate(cols(n)) for j, k in terms(d - b)]


def times(h, a, b, c=1):
    return {(i, j + a, k + b): v * c for (i, j, k), v in h.items() if v * c}


def vector(x, I):
    assert all(u in I for u in x)
    return [x.get(u, 0) for u in I]


def matcols(n, L):
    return Matrix(len(L), n, [v for x in L for v in x]).transpose()


def read(x, t):
    return {u: v for u, v in zip(t, x) if v}


def rows(M, I):
    return Matrix(len(I), M.ncols(), [M[i, j] for i in I for j in range(M.ncols())])


def piv(M):
    r, k = M.rref()
    return [next(j for j in range(M.ncols()) if r[i, j]) for i in range(k)]


@cache
def lin(n, d):
    S = src(n, d)
    T = tgt(n, d)
    ix = {u: i for i, u in enumerate(S)}
    M = Matrix(len(T), len(S))
    for r, (s, j, k) in enumerate(T):
        for (i, a, b), v in cols(n)[s][1][0].items():
            if j >= a and k >= b:
                M[r, ix[i, j - a, k - b]] = v
    return M


def rb(n, d, gens):
    return [(q, j, k) for q, (e, _) in enumerate(gens) for j, k in terms(d - e)]


def basis(n, d, gens):
    S = src(n, d)
    return matcols(
        len(S), [vector(times(gens[q][1], j, k), S) for q, j, k in rb(n, d, gens)]
    )


@cache
def KG(n):
    # Generate the graded kernel using rational row reduction.
    gens = []
    size = n + 1 - len(cols(n))
    for d in range(n + 8):
        M = lin(n, d)
        if M.ncols() == 0:
            continue
        R, k = M.rref()
        B = basis(n, d, gens)
        if k + B.ncols() == M.ncols():
            continue
        assert k + B.ncols() < M.ncols()
        I = [next(j for j in range(M.ncols()) if R[i, j]) for i in range(k)]
        V = []
        for j in range(M.ncols()):
            if j in I:
                continue
            x = [0] * M.ncols()
            x[j] = 1
            for i, t in enumerate(I):
                x[t] = -R[i, j]
            V.append(x)
        A = matcols(M.ncols(), B.transpose().tolist() + V)
        assert (M * A).rank() == 0
        for j in piv(A):
            if j >= B.ncols():
                gens.append((d, read(V[j - B.ncols()], src(n, d))))
        if len(gens) == size:
            break
    assert len(gens) == size
    assert sum(d for d, _ in gens) == sum(range(n + 1)) - sum(d for d, _ in cols(n))
    A = Matrix(n + 1, size)
    for j, (_, g) in enumerate(gens):
        for (i, a, b), c in g.items():
            if not a:
                A[i, j] += c
    assert A.rank() == size
    return gens


def comp(n, e, x):
    out = defaultdict(int)
    for j, (_, L) in enumerate(cols(n)):
        for (i, p, q), w in L[e].items():
            for (k, a, b), v in x.items():
                if i == k:
                    out[j, a + p, b + q] += v * w
    return add(out)


@cache
def transform(n, d, transpose):
    A = lin(n, d) if transpose else basis(n, d, KG(n))
    if transpose:
        A = A.transpose()
    I = piv(A.transpose())
    assert len(I) == A.ncols()
    inv = rows(A, I).inv()
    return (I, inv.transpose()) if transpose else (I, inv)


def localized(n, d, y, p, q):
    if not y:
        return {}
    t = 3 * p + 2 * q
    r = max(
        0,
        max(-(a * p + b * q) for _, a, b in y),
        (max(e for e, _ in KG(n)) - 4 - d + t - 1) // t,
    )
    dd = d + r * t
    Y = times(y, r * p, r * q)
    I, T = transform(n, dd, True)
    m = vector(Y, tgt(n, dd))
    v = (T * matcols(len(m), [m])).entries()
    x = times(read(v, [src(n, dd)[i] for i in I]), -r * p, -r * q, -1)
    assert not add(y, comp(n, 0, x))
    return x


def decomp(n, d, h):
    if not h:
        return {}
    assert not comp(n, 0, h)
    r, s = (max(0, max(-u[i] for u in h)) for i in (1, 2))
    e = d + 3 * r + 2 * s
    y = vector(times(h, r, s), src(n, e))
    I, T = transform(n, e, False)
    w = (T * matcols(len(I), [[y[j] for j in I]])).entries()
    X = times(read(w, rb(n, e, KG(n))), -r, -s)
    assert h == add(*(times(KG(n)[i][1], a, b, v) for (i, a, b), v in X.items()))
    return {u: v for u, v in X.items() if u[1] < 0 and u[2] < 0}


def act(n, i, step):
    d, x = KG(n)[i]
    N = n + step
    if step == 1:
        e = d - 4
        ya = times(comp(N, 1, x), -1, 0, Q(-1, 3))
        yb = times(comp(N, 2, x), 0, -1, Q(1, 2))
        t = {(l + 1, j - 1, k - 1): v * Q(l + 1, 6) for (l, j, k), v in x.items()}
    else:
        e = d + 2
        ya = yb = comp(N, 3, x)
        t = {}
    if all(not terms(g - e - 5) for g in degrees(N)):
        return {}
    va = localized(N, e, ya, 1, 0)
    vb = localized(N, e, yb, 0, 1)
    return decomp(N, e, add(vb, scale(va, -1), t))


def degrees(n):
    return [e for e, _ in KG(n)]


def commutator(top, A):
    C = defaultdict(lambda: defaultdict(int))
    Y = {}
    for n in range(4, top + 1):
        for i, d in enumerate(degrees(n)):
            for (j, a, b), v in A[n, 4, i].items():
                Y[n, i, j, a, b] = v
            for l, g in enumerate(degrees(n + 3)):
                for p, q in terms(d + 6 - g):
                    for (j, a, b), v in A[n + 3, 1, l].items():
                        if a + p < 0 and b + q < 0:
                            C[n, i, l, p, q][n, i, j, a + p, b + q] += v
            for (j, a, b), v in A[n, 1, i].items():
                for l, g in enumerate(degrees(n + 4)):
                    for p, q in terms(degrees(n + 1)[j] + 6 - g):
                        if a + p < 0 and b + q < 0:
                            C[n + 1, j, l, p, q][n, i, l, a + p, b + q] -= v
    I = sorted(set(Y).union(*(set(v) for v in C.values())))
    pivots = {}
    for x, data in [*sorted(C.items(), key=lambda pair: len(pair[1])), (None, Y)]:
        col = add(data)
        while col:
            u = max(col)
            if u not in pivots:
                assert x is not None
                pivots[u] = scale(col, Q(1) / col[u])
                break
            col = add(col, scale(pivots[u], -col[u]))
    rank = len(pivots)
    print("commutator parameters, equations, rank", len(C), len(I), rank, flush=True)


def check(top):
    A = {}
    for n in range(4, top + 4):
        for i, d in enumerate(degrees(n)):
            A[n, 1, i] = act(n, i, 1)
            if n <= top:
                A[n, 4, i] = act(n, i, 4)
        print("generator weights", n, *degrees(n), flush=True)
        transform.cache_clear()
        lin.cache_clear()
    assert all(
        (a, b) == (-1, -1)
        for (_, step, _), rows in A.items()
        if step == 4
        for _, a, b in rows
    )
    print("first curvature negative exponents", -1, -1)
    commutator(top, A)
    return A


def cutoffs():
    for T in (7, 9):
        dp = T - 10
        E = (7 * T - 3 * dp) // 2
        for u in (1, 2):
            for s in (1, 2):
                w = E - 2 - s - 3 * u
                v = dp + 4 * s + 2 * u
                assert 3 * w > 5 * v
                print("r=1", T, s, u, w, v)
    for n in range(4, 31):
        assert all(3 * (n - 3) <= 5 * d for d in degrees(n))
    assert all(min(degrees(n)) > 5 + 4 * (30 - n) for n in (28, 29, 30))


if __name__ == "__main__":
    check(27)
    cutoffs()
