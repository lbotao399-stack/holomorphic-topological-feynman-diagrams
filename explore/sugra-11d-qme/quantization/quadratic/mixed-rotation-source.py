"""Bound overlap sources and test all high rotation poles with three jets."""

from collections import defaultdict
from functools import cache
from itertools import combinations_with_replacement, permutations
from math import comb, factorial, gcd, lcm
from pathlib import Path
from runpy import run_path

from flint import fmpq as Q
from flint import fmpq_mat as Rational
from flint import fmpq_poly as Poly
from flint import fmpz_mat as Mat
from flint import fmpz_poly as Int
from flint import nmod_mat

rotation = run_path(str(Path(__file__).with_name("mixed-rotation.py")))
src = rotation["src"]
scalar = rotation["scalar"]
words = rotation["words"]
base = rotation["base"]
factors = rotation["factors"]
trmat = rotation["trmat"]

upper = 23


def profiles(u):
    return [
        g
        for g in combinations_with_replacement(range(4, upper + 1), 3)
        if sum(g) == 37 - 3 * u
    ]


@cache
def gamma_cols(n):
    # Entries are (y exponent, normalized cubic parameters a,b). In the
    # coefficient of gamma^e the binary degree drops by 3e.

    def block(p, r, q=None, l=None):
        F = {} if q is not None else src["mul"]({(p, 0, 0, 0): 1}, *[src["Z"]] * r)
        depth = (n - 4) // 3 + 1
        W = [{} for _ in range(depth)]
        prev = [{} for _ in W]
        steps = p + r if q is None else q + 1
        for s in range(steps - 1, -1, -1):
            A = [defaultdict(int) for _ in W]
            for (h, i, j, k), v in F.items():
                if h == s + 1:
                    A[0][i, j, k] += v * h
            # prev records the coefficients of W_{s+1}.
            for h in range(1, depth):
                for u, v in prev[h - 1].items():
                    A[h][u] += (s + 1) * v
            if q is not None:
                c = Q(
                    factorial(q) * factorial(l), factorial(l + s + 1) * factorial(q - s)
                )
                W[0] = {
                    (i + l + s + 1, j, k): c * v
                    for (i, j, k), v in src["H"](q - s).items()
                }
            for e in range(depth):
                for (i, j, k), v in W[e].items():
                    t = n - 2 * s - 1 - i - 3 * e
                    assert t >= 0
                    A[e][i + 2, j + 1, k] += 3 * t * v
                    A[e][i + 1, j, k + 1] += (2 * t - i) * v
                    if i:
                        A[e][i - 1, j, k] -= 3 * i * v
            prev = W
            if s:
                W = [
                    {
                        u: -Q(v) / (n - 2 * s - u[0] + 1 - 3 * e)
                        for u, v in L.items()
                        if v
                    }
                    for e, L in enumerate(A)
                ]
        return [src["add"](x) for x in A]

    C = [
        block((n + 2 - 3 * v) // 2, v)
        for v in [*range(1, (n + 2) // 3 + 1), 0]
        if (n - v) % 2 == 0
    ]
    C.extend(block(0, 0, q, n - 2 - 3 * q) for q in range((n - 2) // 3 + 1))
    V = src["cols"](n)
    assert len(C) == len(V)
    for (L, *D), (d, cols) in zip(C, V):
        assert L == cols[0]
        for e, G in enumerate(D, 1):
            assert all(i - d - 2 * e == 3 * a + 2 * b for i, a, b in G)
    if n >= 7:
        assert [q[1] for q in C] == rotation["gamma_cols"](n)
    return C


def lift(n, v, x):
    rows = [x]
    for h in range(1, (upper - n) // 3 + 1):
        m = n + 3 * h
        y = defaultdict(int)
        for l, col in enumerate(gamma_cols(m)):
            for e, z in enumerate(rows):
                for (i, p, q), w in col[h - e].items():
                    for (k, a, b), t in z.items():
                        if i == k:
                            y[l, p + a, q + b] += w * t
        rows.append(src["localized"](m, v - 2 * h, src["add"](y), 0, 1))
    return rows


@cache
def gen(n):
    # All orders of a given generator have one common scale.

    V = []
    for v, x in src["KG"](n):
        Y = lift(n, v, x)
        T = [scalar(n + 3 * i, y) for i, y in enumerate(Y)]
        f = lcm(*(int(t.denom()) for A in T for t in A))
        g = gcd(*(int(e) for A in T for p in A for e in (p * f).numer()))

        def clear(u, f=f, g=g):
            z = u * Q(f, g)
            assert z.denom() == 1
            return z.numer()

        V.append([[clear(u) for u in A] for A in T])
    return V


@cache
def assignments(g, t):
    return [
        p
        for p in permutations(range(3))
        if all(t[p[i]] >= g[i] and (t[p[i]] - g[i]) % 3 == 0 for i in range(3))
    ]


def block(g, t):
    h = 19 - 2 * ((37 - sum(t)) // 3)
    adj = assignments(g, t)
    B = base(t, h)
    assert adj
    vs = []
    for row in words(g):
        parity = (sum(src["KG"](n)[i][0] for n, i in zip(g, row)) + h - 3) % 2
        F = [
            [
                gen(n)[r][(t[j] - n) // 3]
                if t[j] >= n and (t[j] - n) % 3 == 0
                else None
                for j in range(3)
            ]
            for n, r in zip(g, row)
        ]
        J = []
        tmp = {}
        for idx, i, j in B:
            if idx not in tmp:
                tmp[idx] = sum(
                    (
                        F[0][a][idx[a]] * F[1][b][idx[b]] * F[2][c][idx[c]]
                        for a, b, c in adj
                    ),
                    Int([]),
                )
            T = tmp[idx] * factors(i, j)
            L = list(T)
            assert len(L) <= 90 and not any(L[1 - parity :: 2])
            L = L[parity::2]
            J.append(L + [0] * (45 - len(L)))
        vs.extend((Mat(J) * trmat(parity)).transpose().tolist())
    return Mat(vs)


@cache
def retained(n):
    # The gauge columns at y t^2 are individual monomials.
    covered = {r for r in range((n + 2) // 3 + 1) if (n - r) % 2 == 0}
    covered.update(n - 1 - 2 * q for q in range((n - 2) // 3 + 1))
    return tuple(i for i in range(n + 1) if i not in covered)


@cache
def tests(n):
    # At c=1, b=0, J=2+27 a d^2. Remove the factor d^h on
    # the retained index h before testing the Taylor coefficients.
    X = Poly([2, 1])
    D = {}
    for i, (_, row) in enumerate(src["KG"](n)):
        for h in retained(n):
            D[i, h] = sum(
                (
                    z
                    * comb(n - h, k - h)
                    * Q(-1, 3) ** (k - h + b)
                    * Q(1, 27) ** a
                    * X**a
                    for (k, a, b), z in row.items()
                    if k >= h
                ),
                Poly([]),
            )
    return D


def source(g, u):
    m = 2 * u - 5
    indices = words(g)
    grades = [tuple(x[0] for x in src["KG"](n)) for n in g]
    sections = []
    jets = []
    h1 = 0
    for idx in indices:
        weight = m + 14 - sum(v[i] for i, v in zip(idx, grades))
        h1 += len(src["terms"](-weight - 5))
        for j in range(weight // 3 + 1):
            if (weight - j) % 2 == 0:
                sections.append((idx, j))
        h = tuple(retained(n)[i] for i, n in zip(idx, g))
        q = max(0, (15 - sum(h)) // 2)
        if q:
            jets.append((h, q))
    X = Poly([2, 1])
    rows = []
    for idx, j in sections:
        row = []
        for h, q in jets:
            f = Poly([])
            for perm in assignments(g, g):
                t = X**j
                for i, n in enumerate(g):
                    t *= tests(n)[idx[i], h[perm[i]]]
                f += t
            row.extend(f[z] for z in range(q))
        rows.append(row)
    if rows:
        assert Rational(rows).rank() == len(sections)
    return h1, sum(q for _, q in jets), len(sections)


def rank(A):
    return nmod_mat(A, 1000003).rank()


def high_rank():
    checked = 0
    total = 0
    for res in ((0, 0, 1), (0, 2, 2), (1, 1, 2)):
        group = [
            g
            for u in range(5, 9)
            for g in profiles(u)
            if tuple(sorted(n % 3 for n in g)) == res
        ]
        checked += len(group)
        M = []
        widths = [len(base(g, 19 - 2 * ((37 - sum(g)) // 3))) for g in group]
        for g in group:
            matrices = [
                block(g, t).tolist() if assignments(g, t) else None for t in group
            ]
            for i in range(15 * len(words(g))):
                row = []
                for A, n in zip(matrices, widths):
                    row.extend(A[i] if A is not None else [0] * n)
                if any(row):
                    M.append(row)
        r = rank(Mat(M))
        print("residues", *res, "columns", sum(widths), "rank", r, flush=True)
        total += r
    assert checked == sum(len(profiles(u)) for u in range(5, 9))
    return total


def main():
    targets = 0
    print(
        "u | jet degrees | negative Laurent words | Taylor tests | regular words | overlap bound | trace rank | remaining"
    )
    for u in range(3, 9):
        dim = 0
        r = 0
        for g in profiles(u):
            h, t, b = source(g, u)
            d = h + t - b
            y = rank(block(g, g))
            assert d >= y
            dim += d
            r += y
            print(u, *g, h, t, b, d, y, d - y, flush=True)
        print("total", u, dim, r, dim - r, flush=True)
        if u >= 5:
            targets += dim
    full = high_rank()
    assert full == targets
    print("through rotation poles 5 to 8", targets, full, targets - full)


if __name__ == "__main__":
    main()
