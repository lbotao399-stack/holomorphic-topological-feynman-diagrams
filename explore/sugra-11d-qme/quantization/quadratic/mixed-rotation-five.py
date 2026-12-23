"""Exact rank five for the simple rotation map and its passive cancellation."""

from collections import defaultdict
from functools import cache, lru_cache
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import fmpq as Q
from flint import fmpz_mat as Mat
from flint import fmpz_poly as Int

src = run_path(str(Path(__file__).with_name("mixed-rotation-source.py")))
rot = src["rotation"]
block = src["block"]
assign = src["assignments"]
profiles = src["profiles"]
piv = rot["modpiv"]
rows = rot["select_rows"]
cols = rot["select_cols"]
slim = rot["slim"]
selected = [
    ((4, 5, 16), 675),
    ((4, 8, 13), 825),
    ((5, 7, 13), 1245),
    ((5, 10, 10), 660),
    ((7, 8, 10), 1185),
]


@lru_cache(7)
def diag(g):
    A = block(g, g)
    c = piv(A)
    i = piv(cols(A, c).transpose())
    return i, c, rows(A, i)


def solve(h, W):
    i, c, B = diag(h)
    Q, d = (
        cols(B, c).transpose().solve(cols(W, c).transpose()).transpose().numer_denom()
    )
    assert d and Q * B == W * d
    return i, Q, int(d)


def witness(g, k):
    # Subtract ordinary pivot rows from the chosen row at pole four.
    # Then solve, with the same lift on the full row, at pole three.

    A = block(g, g)
    z = rows(A, [k])
    i, a, d = solve(g, z)
    U = Mat([[-v for v in a.entries()] + [d]])
    I = [*i, k]
    assert (U * rows(A, I)).is_zero()
    del A
    W = [(g, I, U, 1)]
    for h in profiles(3):
        if assign(g, h):
            v = U * rows(block(g, h), I)
            i, w, e = solve(h, -v)
            W.append((h, i, w, e))
    D = lcm(*(q for _, _, _, q in W))
    result = {}
    for t in profiles(2):
        if assign(g, t):
            r = None
            for h, i, w, e in W:
                if assign(h, t):
                    Z = (w * rows(block(h, t), i)) * (D // e)
                    if r is None:
                        r = Z
                    else:
                        r += Z
            result[t] = r
    G = gcd(*(int(v) for x in result.values() for v in x.entries()))
    assert G
    return {t: [int(z) // G for z in M.entries()] for t, M in result.items()}


binary = rot["src"]


@cache
def betacols(n):
    # Coefficients of beta^a in the gauge columns at P+beta t.
    # The t exponent is implicit, and a lowers binary degree by 2a.

    def gauge(p, r, q=None, l=None):
        F = [
            {}
            if q is not None or a > r
            else binary["scale"](
                binary["mul"]({(p, 0, 0, 0): 1}, *[binary["Z"]] * (r - a)), comb(r, a)
            )
            for a in range(3)
        ]
        W = [{}, {}, {}]
        for s in range((p + r if q is None else q + 1) - 1, -1, -1):
            A = [defaultdict(int) for _ in W]
            for a in range(3):
                for (h, i, j, k), v in F[a].items():
                    if h == s + 1:
                        A[a][i, j, k] += v * h
                if q is not None and s + a <= q:
                    c = Q(
                        factorial(q) * factorial(l),
                        factorial(l + s + 1) * factorial(q - s - a) * factorial(a),
                    )
                    W[a] = {
                        (i + l + s + 1, j, k): c * v
                        for (i, j, k), v in binary["H"](q - s - a).items()
                    }
                if q is not None and s + a > q:
                    W[a] = {}
                for (i, j, k), v in W[a].items():
                    t = n - 2 * s - 1 - i - 2 * a
                    assert t >= 0, (n, p, r, q, l, i, t, s, a)
                    A[a][i + 2, j + 1, k] += 3 * t * v
                    A[a][i + 1, j, k + 1] += (2 * t - i) * v
                    if i:
                        A[a][i - 1, j, k] -= 3 * i * v
                        if a < 2:
                            A[a + 1][i - 1, j, k] -= i * v
            if s:
                W = [
                    {
                        u: -Q(v) / (n - 2 * s - u[0] + 1 - 2 * a)
                        for u, v in L.items()
                        if v
                    }
                    for a, L in enumerate(A)
                ]
        return [binary["add"](x) for x in A]

    C = [
        gauge((n + 2 - 3 * v) // 2, v)
        for v in [*range(1, (n + 2) // 3 + 1), 0]
        if (n - v) % 2 == 0
    ]
    C.extend(gauge(0, 0, q, n - 2 - 3 * q) for q in range((n - 2) // 3 + 1))
    assert len(C) == len(binary["cols"](n))
    for C0, (d, Z) in zip(C, binary["cols"](n)):
        assert C0[0] == Z[0]
        for c in C0:
            assert all(i - d == 3 * a + 2 * b for i, a, b in c)
    return C


def beta_lift(n, v, x):
    R = [x]
    for h in range(1, min(2, (23 - n) // 2) + 1):
        m = n + 2 * h
        y = defaultdict(int)
        for l, col in enumerate(betacols(m)):
            for e, z in enumerate(R):
                for (i, p, q), w in col[h - e].items():
                    for (k, a, b), t in z.items():
                        if i == k:
                            y[l, p + a, q + b] += w * t
        R.append(binary["localized"](m, v, binary["add"](y), 0, 1))
    return R


@cache
def gen(n):
    V = []
    for v, x in binary["KG"](n):
        T = [rot["scalar"](n + 2 * i, y) for i, y in enumerate(beta_lift(n, v, x))]
        f = lcm(*(int(t.denom()) for A in T for t in A))
        g = gcd(*(int(e) for A in T for p in A for e in (p * f).numer()))

        def clear(u, f=f, g=g):
            z = u * Q(f, g)
            assert z.denom() == 1
            return z.numer()

        V.append([[clear(u) for u in A] for A in T])
    return V


def adj(g, t):
    return [
        p
        for p in permutations(range(3))
        if all(t[p[i]] >= g[i] and (t[p[i]] - g[i]) % 2 == 0 for i in range(3))
    ]


def profile(r):
    return [
        g
        for g in combinations_with_replacement(range(4, 24), 3)
        if sum(g) == 33 - 2 * r
    ]


def beta(g, t):
    # A single overlap family uses the leading prefactor d^(r-1) Delta^7.
    # Each positive power of beta=f/d removes one power of d.

    r = (33 - sum(t)) // 2
    h = 17 - 2 * r
    per = adj(g, t)
    B = rot["base"](t, h)
    assert per
    vs = []
    for row in rot["words"](g):
        parity = (sum(binary["KG"](n)[i][0] for n, i in zip(g, row)) + h - 3) % 2
        F = [
            [
                gen(n)[s][(t[j] - n) // 2]
                if t[j] >= n and (t[j] - n) % 2 == 0 and t[j] - n <= 4
                else None
                for j in range(3)
            ]
            for n, s in zip(g, row)
        ]
        J = []
        tmp = {}
        for idx, i, j in B:
            if idx not in tmp:
                tmp[idx] = sum(
                    (
                        F[0][a][idx[a]] * F[1][b][idx[b]] * F[2][c][idx[c]]
                        for a, b, c in per
                    ),
                    Int([]),
                )
            U = tmp[idx] * rot["factors"](i, j + r - 1)
            L = list(U)
            assert len(L) <= 90 and not any(L[1 - parity :: 2])
            L = L[parity::2]
            J.append(L + [0] * (45 - len(L)))
        vs.extend((Mat(J) * rot["trmat"](parity)).transpose().tolist())
    return Mat(vs)


Doubles = [
    (4, 9, 16),
    (7, 9, 13),
    (9, 10, 10),
    (7, 10, 12),
    (4, 8, 17),
    (8, 8, 13),
    (6, 10, 13),
    (4, 12, 13),
    (4, 10, 15),
]
Triple = (4, 10, 13)


@cache
def getK(t):
    # Verify the right kernel on all ordinary target rows, including
    # the rows omitted in selecting a nonsingular minor.
    _, A = rot["block"](t, 2)
    i = piv(A.transpose())
    V, k = slim(rows(A, i)).nullspace()
    K = slim(V.transpose()).transpose()
    assert len(i) + k == A.ncols() and K.ncols() == k
    assert (A * K).is_zero()
    return K


def main():
    W = []
    for g, k in selected:
        W.append(witness(g, k))
        print("source", *g, "row", k, flush=True)
    diag.cache_clear()
    targets = [
        t
        for t in profile(1)
        if any(t in r for r in W) or any(adj(g, t) for g in Doubles + [Triple])
    ]
    print("ordinary targets", len(targets), flush=True)
    Z = []
    for i, W0 in enumerate(W):
        Y = []
        for t in targets:
            K = getK(t)
            if t in W0:
                V = Mat([W0[t]]) * K
                if V:
                    print("nonzero target", *selected[i][0], "to", *t, flush=True)
                Y.extend(V.entries())
            else:
                Y.extend([0] * K.ncols())
        Z.append(Y)
    X = slim(Mat(Z))
    assert X.rank() == 5
    print("projected dimension", X.ncols(), "rotation rank", X.rank(), flush=True)
    run(X, targets)


def concat(N, blocks):
    out = [[] for _ in range(N)]
    for B in blocks:
        assert B.nrows() == N
        for w, r in zip(out, B.tolist()):
            w.extend(r)
    return Mat(out)


def project(A, Y):
    # Reduce target terms by the leading rows. Check the combinations
    # selected for the certificate on every leading column over Q.

    j = piv(A)
    C = cols(A, j)
    i = piv(C.transpose())
    assert len(i) == len(j)
    X, d = rows(C, i).solve(rows(Y, i)).numer_denom()
    assert d and rows(C, i) * X == rows(Y, i) * d
    R = Y * d - C * X
    w = piv(R.transpose())
    if not w:
        return [], (i, j, X, int(d))
    P, b = (
        rows(C, i).transpose().solve(rows(C, w).transpose()).transpose().numer_denom()
    )
    assert b and P * rows(A, i) == rows(A, w) * b
    assert P * rows(Y, i) * d == rows(C, w) * X * b
    return slim(rows(R, w)).tolist(), (i, j, X, int(d))


def embed(W, support, targets):
    result = []
    for r in W:
        x = []
        i = 0
        for t in targets:
            n = getK(t).ncols()
            if t in support:
                x.extend(r[i : i + n])
                i += n
            else:
                x.extend([0] * n)
        assert len(r) == i
        result.append(x)
    return result


def double(g, targets):
    A = beta(g, g)
    T = [t for t in targets if adj(g, t)]
    Y = concat(A.nrows(), [beta(g, t) * getK(t) for t in T])
    R, (i, j, X, d) = project(A, Y)
    print("double", *g, len(R), flush=True)
    Z = None
    if adj(Triple, g):
        V, k = slim(rows(A, i)).nullspace()
        K = slim(V.transpose()).transpose()
        assert k == K.ncols() == A.ncols() - len(i) and (rows(A, i) * K).is_zero()
        Z = (j, X, d, K, T)
    return embed(R, T, targets), Z


def triple(data, targets):
    # First clear all double-pole components by their chosen ordinary
    # pivot rows. Include their simultaneous changes on simple poles.

    g = Triple
    H = [t for t in profile(2) if adj(g, t)]
    assert set(H) == set(data)
    B = beta(g, g)
    n = B.nrows()
    G = {h: beta(g, h) for h in H}
    A = concat(n, [B] + [G[h] * data[h][3] for h in H])
    T = [t for t in targets if adj(g, t)]
    D = lcm(*(z[2] for z in data.values()))
    Y = concat(n, [beta(g, t) * getK(t) for t in T]) * D
    for h in H:
        j, X, d, _K, S = data[h]
        sub = cols(G[h], j) * X
        pairs = []
        i = 0
        for t in T:
            w = getK(t).ncols()
            if t in S:
                pairs.append(cols(sub, list(range(i, i + w))))
                i += w
            else:
                pairs.append(Mat(n, w))
        assert i == sub.ncols()
        Y -= concat(n, pairs) * (D // d)
    R, _ = project(A, Y)
    print("triple", *g, len(R), flush=True)
    return embed(R, T, targets)


def run(X, targets):
    U = []
    data = {}
    for g in Doubles:
        W, z = double(g, targets)
        if z is not None:
            data[g] = z
        U.extend(W)
    print(
        "selected double rows and augmented ranks",
        Mat(U).rank(),
        Mat(U + X.tolist()).rank(),
        flush=True,
    )
    U.extend(triple(data, targets))
    B = Mat(U)
    print(
        "selected relations and augmented ranks",
        B.nrows(),
        B.rank(),
        Mat(U + X.tolist()).rank(),
        flush=True,
    )
    i = piv(B.transpose())
    A = rows(B, i)
    j = piv(A)
    C, d = (
        cols(A, j).transpose().solve(cols(X, j).transpose()).transpose().numer_denom()
    )
    assert d and C * A == X * d
    print(
        "exact preimages",
        X.nrows(),
        "using",
        A.nrows(),
        "independent relations",
        flush=True,
    )


if __name__ == "__main__":
    main()
