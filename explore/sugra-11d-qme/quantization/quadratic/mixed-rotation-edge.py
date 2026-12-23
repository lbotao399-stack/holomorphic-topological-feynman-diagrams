"""Exact common primitive for the residual Hessian source."""

from collections import defaultdict
from functools import cache
from itertools import permutations, product
from math import comb, factorial, gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import fmpq as Q
from flint import fmpq_mat as Rational
from flint import fmpq_poly as Poly
from flint import fmpz_mat as Mat
from flint import fmpz_poly as Int
from flint import nmod_mat

D = Path(__file__).resolve().parent
T = run_path(str(D / "mixed-rotation-translation.py"))
M = T["M"]
B = T["B"]
R = T["R"]


def degree(k):
    a, b, g = k
    return a + 2 * b + 3 * g


shifts = sorted(
    [
        (a, b, g)
        for a in range(4)
        for b in range(2)
        for g in range(3)
        if (a + 2 * b <= 3 and not g) or (g and not b and a <= 1)
    ],
    key=degree,
)
assert len(shifts) == 10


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
    for L, (d, H), G in zip(C, B["cols"](n), M["gauge"](n)):
        for (a, b, g), v in L.items():
            assert all(i - d - 2 * (a + g) == 3 * j + 2 * k for i, j, k in v)
            if not a:
                assert v == G[b, g]
            if (a, b, g) == (1, 0, 0):
                assert v == H[2]
    return C


def lift(n, v, x):
    rows = {(0, 0, 0): x}
    for h in shifts[1:]:
        m = n + degree(h)
        if m > 26:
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


C = Poly([0, 1])
J = 3 * C - C**3
d = (C**2 - 1) / 3


def scalar(n, x):
    # Include original jet indices beyond the retained support slice,
    # because a displacement in y can move them back into that slice.
    return [
        sum(
            (
                Q(v)
                * comb(n - h, i - h)
                * Q(-1, 3) ** (i - h + k)
                * Q(1, 27) ** j
                * J**j
                * C ** (i - h)
                for (i, j, k), v in x.items()
                if i >= h
            ),
            Poly([]),
        )
        * d**h
        for h in range(n + 1)
    ]


def loss(h):
    a, b, _ = h
    return b + a // 2


def translated(n, h, W):
    # Clear d^loss(h) on this component only.
    a, b, g = h
    m = n + degree(h)
    L = [Poly([]) for _ in range((m + 1) // 2)]
    for i in range(a + 1):
        for k in range((a - i) // 2 + 1):
            t = a - i - 2 * k
            F = W[i, b + k, g]
            factor = (
                d ** (loss(h) - b - k + i)
                * Q(-1, 2) ** i
                * comb(b + k, k)
                * Q(1, 4) ** k
            )
            for j in range(len(L)):
                for z in range(t + 1):
                    if z <= j and t - z <= m - j:
                        L[j] += (
                            factor
                            * comb(j, z)
                            * comb(m - j, t - z)
                            * (C / 2) ** z
                            * Q(-1, 2) ** (t - z)
                            * F[j - z]
                        )
    return L


@cache
def normalized(n, i):
    v, x = B["KG"](n)[i]
    W = {h: scalar(n + degree(h), z) for h, z in lift(n, v, x).items()}
    return {h: translated(n, h, W) for h in W}


@cache
def generator(n, i, poles):
    u, r, s = poles
    L = {
        (a, b, g): V
        for (a, b, g), V in normalized(n, i).items()
        if g < u and a < s and b < r + (s - a - 1) // 2
    }
    f = lcm(*(int(y.denom()) for U in L.values() for y in U))
    g = gcd(*(int(e) for U in L.values() for y in U for e in (y * f).numer()))
    factor = Q(f, g)

    def clear(y):
        X = y * factor
        assert X.denom() == 1
        return X.numer()

    return {h: [clear(y) for y in U] for h, U in L.items()}, factor


def pq(r, s):
    p, q = {
        (1, 1): (0, 7),
        (1, 2): (1, 8),
        (1, 3): (2, 9),
        (1, 4): (1, 9),
        (2, 2): (2, 8),
        (2, 1): (1, 7),
    }[r, s]
    assert p == 2 * q + r - s - 14
    return p, q


@cache
def parts(x):
    return [(a, b, x - a - b) for a in range(x + 1) for b in range(x - a + 1)]


@cache
def target(profile):
    u, r, s, g = profile
    out = defaultdict(list)
    p, q = pq(r, s)
    for v in range(1, u + 1):
        for z in range(1, s + 1):
            for j in range(1 + (s - z) // 2):
                for y in range(1, r + j + 1):
                    for a, b, c in product(
                        parts(s - z - 2 * j), parts(r + j - y), parts(u - v)
                    ):
                        h = tuple(zip(a, b, c))
                        assert all(w in shifts for w in h)
                        m = tuple(n + degree(w) for n, w in zip(g, h))
                        t = (v, y, z, tuple(sorted(m)))
                        assert sum(m) == 40 - 3 * v - 2 * y - z
                        e = p - sum(map(loss, h))
                        assert e >= 0
                        factor = (
                            (-1) ** j
                            * 4 ** (1 - j)
                            * comb(r + j - 1, j)
                            * 3 ** (12 - e - q)
                        )
                        for perm in permutations(range(3)):
                            if all(t[3][perm[k]] == m[k] for k in range(3)):
                                out[t].append((h, perm, e, factor))
    return dict(out)


heads = [
    (3, 1, 2, (4, 4, 19)),
    (2, 1, 2, (5, 6, 19)),
    (1, 1, 3, (4, 5, 23)),
    (1, 1, 3, (5, 6, 21)),
    (1, 1, 4, (4, 8, 19)),
    (1, 1, 4, (5, 7, 19)),
    (1, 1, 4, (6, 6, 19)),
    (1, 2, 2, (4, 6, 21)),
]
profiles = set().union(*(target(s).keys() for s in heads))
assert len(profiles) == 74 and all(set(target(s)) <= profiles for s in profiles)

X = Int([0, 1])


@cache
def trace(q, t, par, m):
    # Suppress 3^-j on each target column c^i d^j.
    P = []
    for j in range(1 + m // 2):
        F = X ** (m - 2 * j) * (X**2 - 1) ** j * (X**2 - 4) ** q
        for i in range(t, 70, 2):
            L = [0] * i + list(F)
            assert len(L) <= 110
            L = L[par::2]
            P.append(L + [0] * (55 - len(L)))
    A = [list(R["tr"](i))[par::2][:15] for i in range(par, 110, 2)]
    H = (Mat(P) * Mat([z + [0] * (15 - len(z)) for z in A])).tolist()
    return Mat(
        [
            [H[35 * j + i][k] for j in range(1 + m // 2) for k in range(15)]
            for i in range(35)
        ]
    )


def block(s, t, pick=None, U=None):
    # Include the h^2 change of the linear pole. A common factor
    # 4*3^12 clears the Laurent and scalar factors for all profiles.
    g = s[3]
    v, y, z, m = t
    N = 23 - 2 * (v + y + z)
    q = pq(s[1], s[2])[1]
    terms = target(s)[t]
    width = len(R["base"](m, N))
    out = []
    res = Mat(U.nrows(), width) if U is not None else None
    active = {}
    if U is not None:
        for i, w in enumerate(pick):
            if any(U[j, i] for j in range(U.nrows())):
                active.setdefault(w // 15, []).append((w % 15, i))
    for wi, w in enumerate(R["words"](g)):
        if U is not None and wi not in active:
            continue
        parity = sum(B["KG"](n)[i][0] for n, i in zip(g, w)) % 2
        V = [generator(n, i, s[:3])[0] for n, i in zip(g, w)]
        F = []
        for (a, b, c), (i, j, k), e, f in terms:
            F.append(
                ([(X**2 - 1) ** e * f * h for h in V[0][a]], V[1][b], V[2][c], i, j, k)
            )
        Z = [None] * width
        for H, idx in M["order"](m, N):
            p = (parity + H) % 2
            L = []
            jmax = N - 3 - H
            for I, _ in idx:
                A = sum(
                    (x[I[i]] * y[I[j]] * z[I[k]] for x, y, z, i, j, k in F), Int([])
                )
                l = list(A)
                assert len(l) <= 70 and not any(l[1 - p :: 2]), (s, t, len(l))
                l = l[p::2]
                L.append(l + [0] * (35 - len(l)))
            T = (Mat(L) * trace(q, p, parity, jmax)).tolist()
            for row, (_, j) in zip(T, idx):
                for k in range(1 + jmax // 2):
                    Z[j + k] = row[15 * k : 15 * k + 15]
        if U is None:
            out.extend(Mat(Z).transpose().tolist())
        else:
            P = [[0] * 15 for _ in range(U.nrows())]
            for j, k in active[wi]:
                for i in range(U.nrows()):
                    P[i][j] = U[i, k]
            res += Mat(P) * Mat(Z).transpose()
    return Mat(out) if U is None else res


rows = M["rows"]
cols = M["cols"]
piv = M["piv"]
prime = T["p"]
one = M["one"]
add = M["add"]


def solve(A, B):
    # Remove each row content before solving. Restore the scalings
    # before using the solution on any of the later blocks.
    W = A.tolist()
    f = [gcd(*(int(x) for x in row)) for row in W]
    L = Mat([[x // c for x in row] for c, row in zip(f, W)])
    P, d, R = M["solve"](L, B)
    P, e = Rational(
        [[Q(x, c) for x, c in zip(row, f)] for row in P.tolist()]
    ).numer_denom()
    return P, d * int(e), R * e


def scale_word(s, w):
    f = Q(1)
    for n, i in zip(s[3], w):
        f *= generator(n, i, s[:3])[1]
    return f


def select(s, A):
    # Include a basis of the visible negative coordinates for
    # each target profile with possible outgoing transitions.
    u, r, z, g = s
    I = M["independent"](A)
    if len(target(s)) == 1 or (u == 3 and z == 1):
        return I, []
    J = piv(rows(A, I))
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
    if not L:
        return I, []
    X = T["cols"](nmod_mat(A, prime), J)
    V = T["mat"](L).transpose()
    H = T["rows"](X, I).solve(T["rows"](V, I))
    W = T["piv"]((V - X * H).transpose())
    return I, W


def kernel(s):
    A = block(s, s)
    I, W = select(s, A)
    assert len(I) == 61 and W == [345, 360, 375, 435]
    P, d, Z = solve(rows(A, I), rows(A, W))
    assert Z.is_zero()
    U = Mat(
        [
            [-x for x in row] + [d * int(i == j) for j in range(4)]
            for i, row in enumerate(P.tolist())
        ]
    )
    return I + W, U, d


@cache
def jet(n, i, e):
    # Raw d=1, c=0 jet. No translation of its arguments is needed.
    h = T["variation"](n, i, e)
    L = [Poly([]) for _ in range(n + 1 + e)]
    for (j, a, b), v in h.items():
        L[j] += v * Q(-1, 3) ** b * Q(1, 27) ** a * C**a
    return L


def raw(s, ix, U, d):
    # Retain the unprojected coefficient and check the total
    # derivative exactly with its original factorials.
    g = s[3]
    e = s[2] - 1
    q = pq(s[1], s[2])[1]
    active = defaultdict(list)
    for i, w in enumerate(ix):
        active[w // 15].append((w % 15, i))
    out = defaultdict(lambda: [Q(0)] * U.nrows())
    for wi, w in enumerate(R["words"](g)):
        if wi not in active:
            continue
        par = sum(B["KG"](n)[i][0] for n, i in zip(g, w)) % 2
        f = scale_word(s, w) * Q(1, d) * Q(1, 27) ** q * Q(-1, 2) ** e
        for z in range(3) if e else [None]:
            t = tuple(n + e * (j == z) for j, n in enumerate(g))
            L = [jet(n, i, e * (j == z)) for j, (n, i) in enumerate(zip(g, w))]
            for a in range(t[0] + 1):
                for b in range(t[1] + 1):
                    c = 20 - a - b
                    if c < 0 or c > t[2]:
                        continue
                    x = L[0][a] * L[1][b] * L[2][c] * (C**2 - 4) ** q * f
                    if not x:
                        continue
                    h = tuple(sorted(zip(t, (a, b, c))))
                    for k, j in active[wi]:
                        v = x[2 * k + par]
                        if v:
                            for i in range(U.nrows()):
                                out[h][i] += U[i, j] * v
    return out


def witness():
    s = heads[0]
    I, U, d = kernel(s)
    W = {s: (I, U, d)}
    V = raw(s, I, U, d)
    coord = [Q(0)] * 4
    word = (0, 1, 4)
    w = R["words"](s[3]).index(word)
    for j, k in enumerate(I):
        if k // 15 == w and k % 15 <= 8:
            z = comb(8, k % 15) * (-4) ** (8 - k % 15)
            for i in range(4):
                coord[i] += Q(z * U[i, j], d) * scale_word(s, word)
    tests = []
    for t in sorted(target(s)):
        if t[0] != 3 or s == t:
            continue
        A = block(t, t)
        K = M["independent"](A)
        F = block(s, t, I, U)
        P, v, Z = solve(rows(A, K), F)
        W[t] = (K, -P, d * v)
        for h, row in raw(t, K, -P, d * v).items():
            for i, x in enumerate(row):
                V[h][i] += x
        tests.extend(Z.transpose().tolist())
    assert len(W) == 3
    # D_0(Y_(4,3)^2 Y_(19,13)).
    x = V.pop(((4, 3), (4, 3), (20, 14)))
    y = V.pop(((4, 3), (5, 4), (19, 13)))
    tests.append([4 * a - 7 * b for a, b in zip(x, y)])
    tests.extend(V.values())
    A = Rational(tests)
    F, k = A.rref()
    assert k == 3
    L = Rational(F.tolist()[:3] + [coord]).solve(Rational([[0], [0], [0], [1]]))
    assert not any((A * L).entries())
    c = (Rational([x]) * L)[0, 0]
    assert c and (Rational([y]) * L)[0, 0] * 7 == 4 * c
    print("raw derivative coefficient", c / 14, flush=True)
    P, z = L.transpose().numer_denom()
    return {s: (I, P * U, int(z) * d) for s, (I, U, d) in W.items()}


def step(jobs, s, number):
    active = [i for i, W in jobs.items() if s in W]
    A = block(s, s)
    I, W = select(s, A)
    if not (active or W):
        return (0, 0)
    old = [jobs[i].pop(s) for i in active]
    B = Mat([v.entries() for v, z in old] + (rows(A, W).tolist() if W else []))
    C = rows(A, I)
    del A
    P, d, Z = solve(C, B)
    ds = [z * d for v, z in old] + [d] * len(W)
    U = Mat(
        [
            [-x for x in row] + [d * int(i == len(old) + j) for j in range(len(W))]
            for i, row in enumerate(P.tolist())
        ]
    )
    for i in range(len(W)):
        assert one(Z, len(old) + i).is_zero()
        tag = (number, i)
        jobs[tag] = {}
        active.append(tag)
    for t in sorted(target(s)):
        if t == s:
            continue
        H = block(s, t, I + W, U)
        for i, j in enumerate(active):
            add(jobs[j], t, one(H, i), ds[i])
    for i, j in enumerate(active):
        add(jobs[j], s, one(Z, i), ds[i])
    killed = M["cancel"](jobs, s)
    for j in [i for i, W in jobs.items() if not W and i[0] > 0]:
        del jobs[j]
    print(*s[:3], *s[3], len(I), len(old), len(W), killed, flush=True)
    return len(W), killed


def main():
    jobs = {(0, 0): {}}
    for s, (I, U, z) in witness().items():
        for t in sorted(target(s)):
            if t[0] <= 2:
                add(jobs[0, 0], t, block(s, t, I, U), z)
    print("initial lower profiles", len(jobs[0, 0]), flush=True)
    print("u r s degrees | pivots incoming added eliminated")
    total = [0, 0]
    for i, s in enumerate(
        sorted(profiles, key=lambda x: (-x[0], -sum(x[1:3]), x[1], x[3])), 1
    ):
        if s[0] <= 2:
            w, k = step(jobs, s, i)
            total[0] += w
            total[1] += k
    assert jobs == {(0, 0): {}}
    print("joint primitive", *total)


if __name__ == "__main__":
    main()
