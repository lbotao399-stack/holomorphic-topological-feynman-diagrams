"""Exact Hessian image, extension and nonlinear tests on the mixed overlap."""

import runpy
from collections import Counter, defaultdict
from functools import cache
from math import comb
from pathlib import Path

import sympy as sp
from flint import fmpq as Q
from flint import fmpq_mat as Matrix

base = runpy.run_path(str(Path(__file__).with_name("singular-transition.py")))
A = base["check"](27)
G = {n: base["KG"](n) for n in range(4, 32)}
D = {n: [d for d, g in h] for n, h in G.items()}
KG = base["KG"]
cols = base["cols"]
terms = base["terms"]
add = base["add"]


def bsrc(n, m, d):
    return [
        (i, j, a, b)
        for i in range(n + 1)
        for j in range(m + 1)
        for a, b in terms(d - i - j)
    ]


def btgt(n, m, d):
    return [
        (s, j, a, b)
        for s, (v, _) in enumerate(cols(n))
        for j in range(m + 1)
        for a, b in terms(d - v - j)
    ]


def blin(n, m, d):
    S = bsrc(n, m, d)
    T = btgt(n, m, d)
    U = btgt(m, n, d)
    A = Matrix(len(T) + len(U), len(S))
    ri = {t: i for i, t in enumerate(S)}
    for k, (s, j, a, b) in enumerate(T):
        for (i, u, v), c in cols(n)[s][1][0].items():
            if a >= u and b >= v:
                A[k, ri[i, j, a - u, b - v]] = c
    for k, (s, j, a, b) in enumerate(U):
        for (i, u, v), c in cols(m)[s][1][0].items():
            if a >= u and b >= v:
                A[len(T) + k, ri[j, i, a - u, b - v]] = c
    return A


def rhs(n, m, x):
    # Differentiate the degree-four and degree-six binary gauge matrices.

    y, t, a, b, g = sp.symbols("y t a b g")

    def bracket(f, h):
        return sp.diff(f, y) * sp.diff(h, t) - sp.diff(f, t) * sp.diff(h, y)

    z = defaultdict(int)
    for j in range(m + 1):
        H = t**3 + b * y**2 * t + a * y**3 + g * y**j * t ** (m - j)
        W = sp.integrate(sp.diff(H, y), t)
        if n == 4:
            fields = [
                2 * y * H + bracket(H, -2 * y**2 * t),
                3 * bracket(H, W),
                -(y**2) * sp.diff(H, t),
            ]
        else:
            V = -sp.integrate(4 * y * H + bracket(H, -3 * y**2 * t), t)
            fields = [
                H**2 + bracket(H, V),
                -4 * bracket(H, sp.integrate(bracket(H, W), t)),
                -(y**4) * sp.diff(H, t),
                -y * H * sp.diff(H, t),
            ]
        for s, F in enumerate(fields):
            G = sp.Poly(F, y, t, a, b, g)
            leading = {
                (i, u, v): Q(str(c)) for (i, l, u, v, e), c in G.terms() if not e
            }
            assert leading == cols(n)[s][1][0], (s, leading, cols(n)[s][1][0])
            for (i, l, u, v, e), c in G.terms():
                if e != 1:
                    continue
                assert i + l == 7
                for (ii, p, q), w in x.items():
                    if ii == i:
                        z[s, j, p + u, q + v] += Q(str(c)) * w
    return add(z)


def timesb(h, p, q, scale=1):
    return {(i, j, a + p, b + q): t * scale for (i, j, a, b), t in h.items()}


def solve(A, rhs):
    Z = Matrix([v + [r] for v, r in zip(A.tolist(), rhs)])
    R, k = Z.rref()
    sol = [0] * A.ncols()
    for i in range(k):
        j = next(t for t in range(Z.ncols()) if R[i, t])
        if j == A.ncols():
            return None
        sol[j] = R[i, A.ncols()]
    assert A * Matrix([sol]).transpose() == Matrix([rhs]).transpose()
    return sol


def bloc(n, m, d, y, z, p, q):
    for r in range(10):
        e = d + 3 * p * r + 2 * q * r
        A = blin(n, m, e)
        rhs = base["vector"](timesb(y, p * r, q * r), btgt(n, m, e)) + base["vector"](
            timesb(z, p * r, q * r), btgt(m, n, e)
        )
        w = solve(A, rhs)
        if w is None:
            continue
        return timesb(base["read"](w, bsrc(n, m, e)), -p * r, -q * r, -1)
    raise ValueError()


def bde(n, m, d, h):
    r, s = (max(0, max(-u[i] for u in h)) for i in (2, 3))
    e = d + 3 * r + 2 * s
    y = base["vector"](timesb(h, r, s), bsrc(n, m, e))
    g = []
    v = []
    for i, (w, f) in enumerate(KG(n)):
        for j, (u, l) in enumerate(KG(m)):
            z = defaultdict(int)
            for (ii, a, b), t in f.items():
                for (jj, c, k), r0 in l.items():
                    z[ii, jj, a + c, b + k] += r0 * t
            for p, q in terms(e - w - u):
                g.append((i, j, p, q))
                v.append(base["vector"](timesb(z, p, q), bsrc(n, m, e)))
    V = base["matcols"](len(y), v)
    X = solve(V, y)
    co = timesb(base["read"](X, g), -r, -s)
    return {u: v for u, v in co.items() if u[2] < 0 and u[3] < 0}


def check():
    d, x = KG(7)[0]
    n, m = 4, 6
    y = rhs(n, m, x)
    z = rhs(m, n, x)
    va = bloc(n, m, d, y, z, 1, 0)
    vb = bloc(n, m, d, y, z, 0, 1)
    out = bde(n, m, d, add(vb, timesb(va, 0, 0, -1)))

    assert out[1, 2, -3, -1] == Q(3976, 7095)
    assert A[7, 1, 0][3, -1, -4] == Q(105138, 83725)
    print("two nonlinear-test coefficients", out[1, 2, -3, -1], A[7, 1, 0][3, -1, -4])


def polys(w, d, k, z=(4, 0)):
    if k == 0:
        if not w:
            for a, b in terms(d):
                yield (), a, b
        return
    if d < 3 * k or w < k:
        return
    for n in range(z[0], min(30, w // k + 3) + 1):
        for i, g in enumerate(D[n]):
            if (n, i) < z or g > d:
                continue
            for p, a, b in polys(w + 3 - n, d - g, k - 1, (n, i)):
                yield ((n, i),) + p, a, b


def mat(x, step):
    p, a, b = x
    out = defaultdict(int)
    for r, (n, i) in enumerate(p):
        assert (n, step, i) in A, (n, step, i)
        for (j, c, e), v in A[n, step, i].items():
            if a + c >= 0 or b + e >= 0:
                continue
            pp = tuple(sorted(p[:r] + p[r + 1 :] + ((n + step, j),)))
            out[pp, a + c, b + e] += v
    return {u: v for u, v in out.items() if v}


def action(m, j, x):
    # Multiplication by the Hessian pole variable on the split Laurent module.
    # For odd m the common nonzero factor 1/N is immaterial to ranks.

    N = (m - 3) // 2
    if m % 2 == 0:
        return {(j, *p): v for p, v in x.items()}
    z = defaultdict(int)
    for (p, a, b), v in x.items():
        if j < N and b < -1:
            z[j, p, a, b + 1] += v * (N - j)
        if j and a < -2:
            z[j - 1, p, a + 2, b] += v * j
    return {u: v for u, v in z.items() if v}


def rank(ms):
    # Order every constraint row above the Moyal output.
    # Boundary columns enter first, then joint input columns.

    piv = {}
    for x, c in ms:
        while c:
            u = max(c)
            if u not in piv:
                v = Q(1) / c[u]
                piv[u] = {j: w * v for j, w in c.items()}
                yield x, piv[u]
                break
            z = c[u]
            for j, w in piv[u].items():
                t = c.get(j, 0) - z * w
                if t:
                    c[j] = t
                else:
                    c.pop(j, None)


@cache
def term(a, b, dep):
    z = defaultdict(int)
    for p in range(min(a + 1, (dep + 1) // 2)):
        for s in range(min(a - p + 1, dep - 2 * p)):
            for t in range(min(b + 1, dep - 2 * p - s)):
                z[p, t + s] += (
                    comb(a, p)
                    * comb(a - p, s)
                    * comb(b, t)
                    * (-1) ** s
                    * 2 ** (a - p - s)
                    * (-3) ** (b - t)
                )
    return {u: v for u, v in z.items() if v}


@cache
def der(n, i, dep):
    out = defaultdict(int)
    for (r, a, b), v in G[n][i][1].items():
        for (p, q), z in term(a, b, dep).items():
            for l in range(min(r + 1, dep - 2 * p - q)):
                out[l, p, q] += z * comb(n - l, r - l) * (-1) ** (r - l) * v
    return {l: z for l, z in out.items() if z}


@cache
def expan(p, depth):
    if depth <= 0:
        return {}
    if not p:
        return {((), 0, 0): 1}
    out = defaultdict(int)
    n, i = p[0]
    for (l, ap, ab), z in der(n, i, depth).items():
        for (k, p0, q0), v in expan(p[1:], depth - l - 2 * ap - ab).items():
            out[tuple(sorted(((n, l),) + k)), p0 + ap, q0 + ab] += z * v
    return {u: v for u, v in out.items() if v}


def regular(p, a, b, N, j, v, deg, full):
    # Extract the forbidden powers of the inverse last cubic coefficient.
    # Only the top two Laurent components are required.

    if j < N - 1:
        return {}
    row = defaultdict(int)
    for l in range(max(N - 1, 0), j + 1):
        dep = v + 2 * N - deg - 3 * l
        if dep < 1:
            continue
        for (ap, ab), vx in term(a + 2 * (j - l), b + N - j, dep).items():
            if not full and (ap or ab):
                continue
            for (c, pi, qi), z in expan(p, dep - 2 * ap - ab).items():
                if not full and (pi or qi):
                    continue
                row[2, (c, l, pi + ap, qi + ab)] += vx * z * comb(j, l)
    return {u: x for u, x in row.items() if x}


def blocktest(T, m, u, k, extra=False):
    dp = T - 10
    E = 2 * T + 15
    w = E - m - 3 * u
    N = (m - 3) // 2
    v = dp + 2 * u + 4 * m - 2 * N - 8
    J = {}
    for j in range(N + 1):
        for x in polys(w, v - 4 * j, k):
            if x[1:] != (0, 0):
                continue
            y = mat(x, 4)
            if y:
                J[j, x] = {(0, (j, *p)): c for p, c in y.items()}
    if not J:
        return (0, 0, 0, 0)
    size = len(J)

    def stream():
        NN = (m - 2) // 2
        for j in range(NN + 1):
            d = v + 2 + 4 - 2 * (NN - N) - 4 * j
            for x in polys(w + 3, d, k):
                y = action(m + 1, j, mat(x, 1))
                if y:
                    yield "b", {(0, a): b for a, b in y.items()}
        deg = 3 * m - 15 + 2 * u - k
        for j in range(N + 1):
            for x in polys(w, v - 4 * j, k):
                y = action(m, j, mat(x, 1))
                row = J.pop((j, x), {})
                row.update({(1, a): b for a, b in y.items()})
                if extra:
                    p, a, b = x
                    if (T, m, u, k) == (9, 19, 1, 5):
                        if (j, p, a, b) == (
                            8,
                            ((4, 0), (4, 1), (4, 1), (7, 0), (7, 0)),
                            0,
                            0,
                        ):
                            row[3, 0] = 1
                    elif (T, m, u, k) == (9, 17, 1, 4):
                        if tuple(n for n, q in p) in [(4, 5, 7, 9), (4, 7, 7, 7)]:
                            row.update(regular(p, a, b, N, j, v, deg, True))
                    else:
                        row.update(regular(p, a, b, N, j, v, deg, False))
                if row:
                    yield "J", row

    z = Counter()
    for mode, c in rank(stream()):
        z[mode, max(c)[0]] += 1
    expan.cache_clear()
    return size, z["b", 0], z["J", 0], sum(z.values())


def alltests(T):
    t = Counter()
    g = Counter()
    E = 2 * T + 15
    for m in range(3, E - 3):
        for u in (1, 2):
            for k in range(1, E - m - 3 * u + 1):
                a, b, c, _r = blocktest(T, m, u, k)
                if c:
                    L = blocktest(T, m, u, k, True)
                    print(T, m, u, k, a, b, c, L, flush=True)
                    g["after"] += L[2]
                    assert a == L[0] and b == L[1]
                t["M"] += a
                t["B"] += b
                t["res"] += c

    assert not g["after"]
    print("TOTAL", T, t["M"], t["B"], t["res"], g["after"])


if __name__ == "__main__":
    check()
    for T in (7, 9):
        alltests(T)
