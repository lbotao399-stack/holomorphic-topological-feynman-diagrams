"""Ordinary input test with the first passive doubles at every rotation pole."""

from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations, product
from math import comb, factorial, prod
from pathlib import Path
from runpy import run_path

from flint import fmpq as Q
from flint import nmod_mat

D = Path(__file__).resolve().parent
E = run_path(str(D / "mixed-rotation-edge.py"))
T = E["T"]
M = E["M"]
B = E["B"]
R = E["R"]
p = T["p"]
mat = T["mat"]
poly = T["poly"]
piv = T["piv"]
mod = T["mod"]
pq = E["pq"]
parts = E["parts"]
degree = E["degree"]


def rows(A, I):
    return T["rows"](A, I) if I else nmod_mat(0, A.ncols(), p)


def cols(A, J):
    return T["cols"](A, J) if J else nmod_mat(A.nrows(), 0, p)


def profiles(u, r, z):
    return [
        (u, r, z, g)
        for g in combinations_with_replacement(range(4, 21), 3)
        if sum(g) == 40 - 2 * r - z - 3 * u
    ]


shifts = sorted(
    [(a, b, g) for a, b in ((0, 0), (1, 0), (0, 1)) for g in range(6)], key=degree
)


@cache
def gauge(n):
    # Binary gauge columns for the normalized deformation by
    # y^2 and t, including the rotation term at every power of z.
    terms = [h for h in shifts if n - degree(h) >= 4]

    def col(p, r, q=None, l=None):
        F = {}
        for a, b, g in terms:
            F[a, b, g] = {}
            if q is None and not g and a + b <= r:
                F[a, b, g] = B["scale"](
                    B["mul"]({(p, 2 * a, 0, 0): 1}, *[B["Z"]] * (r - a - b)),
                    comb(r, a) * comb(r - a, b),
                )
        W = {pair: {} for pair in terms}
        prev = {pair: {} for pair in terms}
        for s in range((p + r if q is None else q + 1) - 1, -1, -1):
            A = {pair: defaultdict(int) for pair in terms}
            for h in terms:
                a, b, g = h
                if not g:
                    for (z, i, j, k), v in F[h].items():
                        if z == s + 1:
                            A[h][i, j, k] += v * z
                    if q is not None:
                        W[h] = {}
                        if s + a + b <= q:
                            c = Q(
                                factorial(q) * factorial(l),
                                factorial(l + s + 1)
                                * factorial(q - s - a - b)
                                * factorial(a)
                                * factorial(b),
                            )
                            W[h] = {
                                (i + 2 * a + l + s + 1, j, k): c * v
                                for (i, j, k), v in B["H"](q - s - a - b).items()
                            }
                else:
                    for i, v in prev[a, b, g - 1].items():
                        A[h][i] += (s + 1) * v
                for (i, j, k), v in W[h].items():
                    t = n - 2 * s - 1 - i - degree(h)
                    assert t >= 0
                    A[h][i + 2, j + 1, k] += 3 * t * v
                    A[h][i + 1, j, k + 1] += (2 * t - i) * v
                    if (a + 1, b, g) in A:
                        A[a + 1, b, g][i + 1, j, k] += 2 * t * v
                    if i:
                        A[h][i - 1, j, k] -= 3 * i * v
                        if (a, b + 1, g) in A:
                            A[a, b + 1, g][i - 1, j, k] -= i * v
            prev = W
            if s:
                W = {
                    h: {
                        u: -Q(v) / (n - 2 * s - u[0] + 1 - degree(h))
                        for u, v in L.items()
                        if v
                    }
                    for h, L in A.items()
                }
        return {k: B["add"](v) for k, v in A.items()}

    C = [
        col((n + 2 - 3 * v) // 2, v)
        for v in [*range(1, (n + 2) // 3 + 1), 0]
        if (n - v) % 2 == 0
    ]
    C.extend(col(0, 0, q, n - 2 - 3 * q) for q in range((n - 2) // 3 + 1))
    assert len(C) == len(B["cols"](n))
    for L, (d, H), G in zip(C, B["cols"](n), E["gauge"](n)):
        for (a, b, g), v in L.items():
            assert all(i - d - 2 * (a + g) == 3 * j + 2 * k for i, j, k in v)
            if (a, b, g) in G:
                assert v == G[a, b, g]
            if (a, b, g) == (1, 0, 0):
                assert v == H[2]
    for L, G in zip(C, M["src"]["gamma_cols"](n)):
        for j, v in enumerate(G):
            if (0, 0, j) in L:
                assert L[0, 0, j] == v
    return C


@cache
def lift(n, index):
    v, x = B["KG"](n)[index]
    rows = {(0, 0, 0): x}
    for h in shifts[1:]:
        m = n + degree(h)
        if m > 20:
            continue
        a, b, g = h
        y = defaultdict(int)
        for l, col in enumerate(gauge(m)):
            for (c, d, f), z in rows.items():
                if a < c or b < d or g < f:
                    continue
                for (i, p, q), w in col[a - c, b - d, g - f].items():
                    for (k, r, s), t in z.items():
                        if i == k:
                            y[l, p + r, q + s] += w * t
        rows[h] = B["localized"](m, v - 2 * (a + g), B["add"](y), 0, 1)
    return rows


@cache
def generator(n, i):
    W = {h: E["scalar"](n + degree(h), z) for h, z in lift(n, i).items()}
    return {h: [poly([mod(v) for v in x]) for x in E["translated"](n, h, W)] for h in W}


@cache
def target(s):
    # A passive double either stays at the same poles or moves to
    # the simple poles. Sum all placements of the rotation orders.
    u, r, z, g = s
    out = defaultdict(list)
    for v in range(3, u + 1):
        for y in range(1, r + 1):
            for b in range(1, z + 1):
                for A, F, G in product(parts(z - b), parts(r - y), parts(u - v)):
                    h = tuple(zip(A, F, G))
                    m = tuple(n + degree(w) for n, w in zip(g, h))
                    t = (v, y, b, tuple(sorted(m)))
                    for perm in permutations(range(3)):
                        if all(t[3][perm[i]] == m[i] for i in range(3)):
                            out[t].append((h, perm))
    return dict(out)


@cache
def trace(q, t, par, m):
    return nmod_mat(E["trace"](q, t, par, m), p)


C = poly([0, 1])


def block(s, t, ix=None):
    # On a linear-pole drop, d cancels the d^-1 in the lift.
    # Use the same 4*3^12 scaling of the trace as in the edge test.
    g = s[3]
    v, y, z, m = t
    N = 23 - 2 * (v + y + z)
    p0, q = pq(s[1], s[2])
    e = p0 - s[1] + y
    assert e >= 0
    factor = 4 * 3 ** (12 - e - q) * (C**2 - 1) ** e
    width = len(R["base"](m, N))
    ws = R["words"](g)
    if ix is None:
        ix = list(range(15 * len(ws)))
    if not width:
        return nmod_mat(len(ix), 0, p)
    loc = defaultdict(list)
    for j, i in enumerate(ix):
        loc[i // 15].append((j, i % 15))
    out = [None] * len(ix)
    for wi, positions in loc.items():
        w = ws[wi]
        par = sum(B["KG"](n)[i][0] for n, i in zip(g, w)) % 2
        V = [generator(n, i) for n, i in zip(g, w)]
        F = [
            ([factor * x for x in V[0][a]], V[1][b], V[2][c], i, j, k)
            for (a, b, c), (i, j, k) in target(s)[t]
        ]
        Z = [None] * width
        for H, idx in M["order"](m, N):
            parity = (par + H) % 2
            L = []
            jmax = N - 3 - H
            for I, _ in idx:
                A = sum(
                    (x[I[i]] * y[I[j]] * z[I[k]] for x, y, z, i, j, k in F), poly([])
                )
                l = A.coeffs()
                assert len(l) <= 70 and not any(l[1 - parity :: 2])
                l = l[parity::2]
                L.append(l + [0] * (35 - len(l)))
            P = (mat(L) * trace(q, parity, par, jmax)).tolist()
            for row, (_, j) in zip(P, idx):
                for k in range(1 + jmax // 2):
                    Z[j + k] = row[15 * k : 15 * k + 15]
        W = mat(Z).transpose().tolist()
        for j, k in positions:
            out[j] = W[k]
    return mat(out)


@cache
def normalizedraw(n, i):
    R0 = {}
    for h, U in lift(n, i).items():
        m = n + degree(h)
        L = [poly([]) for _ in range(m + 1)]
        for (j, a, b), z in U.items():
            L[j] += mod(z * Q(-1, 3) ** b * Q(1, 27) ** a) * poly([0] * a + [1])
        R0[h] = L
    return R0


@cache
def labels(v):
    t = 23 - 5 * v
    return [
        (a, b, c, i)
        for a, b, c in combinations_with_replacement(range(t + 1), 3)
        if a + b + c == t
        for i in range(15 + 2 * v - sum(max(0, 4 - j) for j in (a, b, c)))
    ]


@cache
def project(v, h):
    idx = {x: i for i, x in enumerate(labels(v))}
    out = defaultdict(int)
    for per in permutations(h):
        modes = tuple(n - i for n, i in per)
        if modes != tuple(sorted(modes)):
            continue
        x, _y, z = [i - max(0, 4 - l) for (n, i), l in zip(per, modes)]
        coeff = pow(prod(factorial(i) for n, i in per), -1, p) * (-1) ** z
        for j in range(z + 1):
            out[idx[*modes, x + j]] += coeff * comb(z, j)
    return {k: v % p for k, v in out.items() if v % p}


def raw(s, v):
    u, r, z, g = s
    q = pq(r, z)[1]
    if v > u:
        return nmod_mat(15 * len(R["words"](g)), len(labels(v)), p)
    out = []
    adjustments = []
    for a, b, c in product(parts(z - 1), parts(r - 1), parts(u - v)):
        h = tuple(zip(a, b, c))
        t = tuple(n + degree(x) for n, x in zip(g, h))
        adjustments.append((h, t))
    for w in R["words"](g):
        vs = [[0] * len(labels(v)) for _ in range(15)]
        scale = mod(Q(-1, 2) ** (z - 1) * Q(1, 27) ** q)
        par = sum(B["KG"](n)[i][0] for n, i in zip(g, w)) % 2
        P = (poly([-4, 0, 1]) ** q) * scale
        for h, t in adjustments:
            F = [normalizedraw(n, i)[x] for n, i, x in zip(g, w, h)]
            for a in range(t[0] + 1):
                if not F[0][a]:
                    continue
                for b in range(t[1] + 1):
                    c = 14 + 2 * v - a - b
                    if c < 0 or c > t[2] or not F[1][b] or not F[2][c]:
                        continue
                    x = F[0][a] * F[1][b] * F[2][c] * P
                    L = x.coeffs()
                    assert not any(L[1 - par :: 2])
                    projs = project(v, tuple(sorted(zip(t, (a, b, c)))))
                    for k, val in enumerate(L[par::2][:15]):
                        if val:
                            for i, y in projs.items():
                                vs[k][i] += int(val) * y
        out.extend(vs)
    return mat([[x % p for x in row] for row in out])


def Vneg(s):
    u, r, z, g = s
    m = r + 3 * z + 2 * u - 9
    l = 14 + z - r
    q = pq(r, z)[1]
    L = []
    words = R["words"](g)
    for wi, w in enumerate(words):
        v = sum(B["KG"](n)[i][0] for n, i in zip(g, w))
        for b in range(1, 1 + (v - m - l - 2) // 3):
            if (v - m - l - b) % 2:
                continue
            V = [0] * (15 * len(words))
            for j in range(q + 1):
                k = (b + 2 * j - 1 - v % 2) // 2
                if k < 15:
                    V[wi * 15 + k] = comb(q, j) * (-4) ** (q - j)
            L.append(V)
    return mat(L).transpose() if L else None


@cache
def testjet(n, idx, h):
    A = M["src"]["tests"](n)[idx, h]
    return poly([mod(x) for x in A])


def coordinates(s):
    u, r, z, g = s
    m = 2 * u + r + 3 * z - 9
    l = 14 + z - r
    q = pq(r, z)[1]
    ws = R["words"](g)
    inds = [tuple(M["src"]["retained"](n)[i] for n, i in zip(g, w)) for w in ws]
    tests = [(h, (l + 1 - sum(h)) // 2) for h in inds if sum(h) < l]
    P = poly([2, 1])
    perm = [t for t in permutations(range(3)) if all(g[i] == g[t[i]] for i in range(3))]
    V = []
    U = []
    negative = 0
    for w in ws:
        v = sum(B["KG"](n)[i][0] for i, n in zip(w, g))
        negative += len(B["terms"](v - m - l - 5))
        terms = []
        for h, depth in tests:
            A = sum(
                (
                    prod(testjet(n, i, h[t[k]]) for k, (n, i) in enumerate(zip(g, w)))
                    for t in perm
                ),
                poly([]),
            )
            terms.append((A, depth))

        def row(Q, terms=terms):
            return [int(t[j]) for F, dep in terms for t in [F * Q] for j in range(dep)]

        for j, k in B["terms"](m + l - v):
            U.append(row(P**j))
        for a in range(15):
            y = 2 * a + v % 2 + 1
            J = sum(
                (
                    comb(q, j) * (-4) ** (q - j) * P ** (2 * j - y)
                    for j in range((y + 1) // 2, q + 1)
                ),
                poly([]),
            )
            V.append(row(J))
    V = mat(V)
    if not U:
        return V, negative + V.ncols()
    U = mat(U)
    I = piv(U.transpose())
    assert len(I) == U.nrows()
    Y = rows(U, I)
    J = piv(Y)
    return V - cols(V, J) * cols(Y, J).inv() * Y, negative + V.ncols() - len(I)


def prepare(s):
    # Ordinary support pivots and enough additional rows for the
    # joint test. The Taylor data select rows when the free Laurent
    # coefficients alone do not distinguish the whole kernel.
    A = block(s, s)
    I = piv(A.transpose())
    Y = rows(A, I)
    J = piv(Y)
    inv = cols(Y, J).inv() if J else nmod_mat(0, 0, p)
    K = [i for i in range(A.ncols()) if i not in J]
    D, bnd = coordinates(s)
    d = bnd - len(I)
    assert d >= 0
    W = []
    if d:
        V = Vneg(s)
        if V is not None:
            D = mat([a + b for a, b in zip(V.tolist(), D.tolist())])
        W = piv((D - cols(A, J) * inv * rows(D, I)).transpose())
        assert len(W) == d, (s, len(W), d)
    U = cols(rows(A, W), J) * inv if W else None
    if W:
        assert not any((rows(A, W) - U * Y).entries())
    return (I, W, U), (J, K, inv, cols(Y, K))


def reduced(s, base, info):
    # Incoming blocks use the ordinary pivots, carrying every
    # adjustment to all lower support and translation coordinates.
    I, W, U = base
    ix = I + W
    H = {}
    C = {v: rows(raw(s, v), ix) for v in (3, 4)}
    for t in target(s):
        if t == s:
            continue
        F = block(s, t, ix)
        (J, K, D, Y), H0, C0 = info[t]
        P = cols(F, J) * D
        if K:
            H[t] = H.get(t, nmod_mat(len(ix), len(K), p)) + cols(F, K) - P * Y
        for k, Z in H0.items():
            H[k] = H.get(k, nmod_mat(len(ix), Z.ncols(), p)) - P * Z
        for k, Z in C0.items():
            C[k] -= P * Z
    inds = list(range(len(I)))
    extra = list(range(len(I), len(ix)))

    def first(D):
        return {k: rows(L, inds) for k, L in D.items()}

    def later(D):
        return {k: rows(L, extra) - U * rows(L, inds) for k, L in D.items()}

    x = (later(H), later(C)) if W else None
    return first(H), first(C), x


def ranks(seed, info):
    matrix = []
    n = sum(len(diag[1]) for diag, H, C in info.values())
    for U, V in seed:
        for i in range(V[3].nrows()):
            row = []
            for t, ((J, K, X, Y), H0, C0) in info.items():
                if t in U:
                    row.extend(int(U[t][i, j]) for j in range(len(K)))
                else:
                    row.extend([0] * len(K))
            for v in (3, 4):
                row.extend(int(V[v][i, l]) for l in range(V[v].ncols()))
            matrix.append(row)
    return len(matrix), mat([v[:n] for v in matrix]).rank(), mat(matrix).rank()


def main():
    info = {}
    seed = []
    total = diag = 0
    print("u r s | profiles overlap ordinary residual support joint remaining")
    for u in range(3, 9):
        for r, z in ((1, 1), (2, 1), (1, 2)):
            group = profiles(u, r, z)
            if not group:
                continue
            for s in group:
                base, pivot = prepare(s)
                I, W, _U = base
                total += len(I) + len(W)
                diag += len(I)
                H, C, more = reduced(s, base, info)
                info[s] = (pivot, H, C)
                if more is not None:
                    seed.append(more)
            size, a, b = ranks(seed, info)
            assert size == total - diag
            print(
                u,
                r,
                z,
                len(group),
                total,
                diag,
                size,
                diag + a,
                diag + b,
                size - b,
                flush=True,
            )
    assert size - b == 1


if __name__ == "__main__":
    main()
