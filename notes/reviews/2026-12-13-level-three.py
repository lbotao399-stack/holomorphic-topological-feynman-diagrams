"""Independent curl ranks and polynomial dual certificates of the two-ghost lift."""

import json
from collections import Counter
from fractions import Fraction
from math import lcm
from flint import fmpz_mat, fmpz_poly
import sympy as sp
from random import Random
from functools import cache

x, y, z, q, b = sp.symbols("x y z q b")


@cache
def relations(section):
    p = (x * x + b * (y * y - 2 * q) - (1 + b) * z * z) / 2
    f = [2, x]
    g = [2, y]
    for k in range(4):
        f.append(x * f[-1] - p * f[-2])
        g.append(y * g[-1] - q * g[-2])
    gens = [(f[i] + b * g[i] - (1 + b) * z**i, i) for i in (3, 4, 5)] + [
        ((z * z - x * z + p) * (z * z - y * z + q), 4)
    ]
    out = []
    for r, d in gens:
        G = sp.Poly(4 * r.subs(y, -x) if section else 4 * r, x, y, z, q)
        a = {
            tuple(v): fmpz_poly(list(map(int, sp.Poly(c, b).all_coeffs()[::-1])))
            for v, c in G.as_dict().items()
        }
        out.append((d, a))
    return out


def monomials(d, section):
    return [
        (i, j, d - i - j - 2 * l, l)
        for i in range(d + 1)
        for j in range((not section) * (d - i) + 1)
        for l in range((d - i - j) // 2 + 1)
    ]


def matrix(d, section):
    columns = monomials(d, section)
    R = []
    for r, a in relations(section):
        for u in monomials(d - r, section):
            R.append(
                {
                    columns.index(tuple(t + s for t, s in zip(u, v))): p
                    for v, p in a.items()
                }
            )
    return R, len(columns)


def evaluate(R, h, n):
    A = fmpz_mat(len(R), n)
    for i, row in enumerate(R):
        for j, p in row.items():
            A[i, j] = p(h)
    return A


def pivot(A):
    R, _, r = A.rref()
    return [next(j for j in range(R.ncols()) if R[i, j]) for i in range(r)]


def independent(n, section=False, augment=False):
    rows, m = matrix(n, section)
    if augment:
        cols = monomials(n, section)
        powers = sp.Poly((x + b * y - (1 + b) * z) ** n, x, y, z, q)
        rows.append(
            {
                cols.index(u): fmpz_poly(
                    list(map(int, sp.Poly(v, b).all_coeffs()[::-1]))
                )
                for u, v in powers.terms()
            }
        )
    r = evaluate(rows, 3, m).rank()
    if section:
        assert r == m == 36
    else:
        assert m - r == [12, 17, 20, 20, 17, 13, 12][n - 3] - int(augment)
    assert evaluate(rows, -2, m).rank() == r - (
        max(n - 7, 0) + int(augment and n == 8) if not section else 0
    )
    assert evaluate(rows, 2, m).rank() == r - int(augment and n == 8)
    # All next-order minors vanish. Use separate degree bounds row by row.
    upper = None
    if r < min(m, len(rows)):
        upper = sum(sorted(max(f.degree() for f in u.values()) for u in rows)[-r - 1 :])
        for w in range(-upper, 1):
            assert evaluate(rows, w, m).rank() <= r
    rng = Random(9917)
    G = fmpz_poly()

    def strip(p):
        B = fmpz_poly([0, 1])
        for f in (B, B + 1, B - 1, B + 2, 2 * B + 1) + (
            (B - 2, 2 * B - 1) if augment and n == 8 else ()
        ):
            assert p
            while not p % f:
                p = p // f
        return p

    result = []
    for trial in range(5):
        order = list(range(m))
        rng.shuffle(order)
        rng.shuffle(rows)
        R = [{order[j]: p for j, p in row.items()} for row in rows]
        I = pivot(evaluate(R, 3, m).transpose())
        J = pivot(evaluate([R[i] for i in I], 3, m))
        K = {v: i for i, v in enumerate(J)}
        M = [{K[j]: p for j, p in R[i].items() if j in K} for i in I]
        bound = sum(max(p.degree() for p in row.values()) for row in M)
        base = fmpz_poly([1])
        f = fmpz_poly()
        for v in range(-bound // 2, bound // 2 + 1):
            a = evaluate(M, v, r).det()
            if f(v) != a:
                q0, r0 = divmod(a - f(v), base(v))
                assert not r0
                f += base * q0
            base *= fmpz_poly([-v, 1])
        assert f.degree() <= bound
        G = G.gcd(f)
        result.append([bound, f.degree(), G.degree()])
        if not strip(G).degree():
            break
    assert strip(G).degree() == 0
    return dict(
        degree=n,
        section=section,
        augment=augment,
        columns=m,
        rows=len(rows),
        generic=r,
        at_minus_two=evaluate(rows, -2, m).rank(),
        at_two=evaluate(rows, 2, m).rank(),
        larger_bound=upper,
        minors=result,
        gcd=str(G.factor()[1]),
    )


X, Y, T, U = sp.symbols("X Y T U")


def targets(n):
    def fixed(T, j):
        return T ** (j - 2) * (T - X) * (T - Y)

    def gauge(j):
        return X**j + b * Y**j

    def curl(i, j, k):
        return gauge(i) * T**j * U**k - gauge(j) * T**i * U**k + gauge(k) * T**i * U**j

    pairs = [fixed(T, 4) * fixed(U, 5), curl(2, 3, 4)]
    if n == 12:
        pairs = [v * f for v in [X, Y] for f in pairs] + [
            fixed(T, 4) * fixed(U, 6),
            curl(2, 3, 5),
        ]
    out = []
    for f in pairs:
        p = sp.expand(f - f.subs({T: U, U: T}, simultaneous=True))
        assert not sp.expand(p.subs(T, X) + b * p.subs(T, Y))
        out.append(sp.Poly(p, T, U, X, Y, b).as_dict())
    return out


def fields(n, cap=0):
    return [
        (i, d, j, x, y, z, r)
        for i in range(2)
        for d in range(1, n - 4)
        for j in range(2, n - d - 2)
        for z in range(n - d - j - 2)
        for y in range(n - d - j - z - 2)
        for x in [n - d - j - z - y - 3]
        if y <= x
        for r in range(cap + 1)
    ]


def images(arg):
    i, d, j, x, y, z, r = arg
    F = Counter()

    def mark(a, b, c, h, r):
        F["m", i, h, max(a, b), min(a, b), c, r] += 1

    mark(x + j, y, z, d, r + i)
    mark(x, y + j, z, d, r + i)
    mark(x, y, z + j, d, r + 1 - i)
    F["m", i, d + j, x, y, z, r + i] -= 1
    for left, extra in [(x, y), (y, x)]:
        p, q = (left, z) if i == 0 else (z, left)
        F["k", j, d + extra + 1, p, q, r] += 1
    return F


def target(A):
    R = Counter()

    def K(j, m, x, y, r, c):
        if m >= 2:
            R["k", j, m, x, y, r] += c

    for (l, j, x, y, r), coef in A.items():
        c = int(coef)
        for i in range(2):
            a, b = (x, y) if i == 0 else (y, x)
            R["m", i, j, max(l - 1, a), min(l - 1, a), b, r + 2 * i] += c
            K(j, l, x, y, r + i, -c)
            if i == 0:
                K(j, x + 1, l - 1, y, r, -c)
            else:
                K(j, y + 1, x, l - 1, r + 1, -c)
        K(j, l - 1, x + 1, y, r, -l * c)
        K(j, l - 1, x, y + 1, r + 1, -l * c)
    return R


def solve(n, d):
    columns = [images(k) for k in fields(n, d)]
    targets1 = [target(a) for a in targets(n)]
    rows = sorted(set().union(*(c.keys() for c in columns + targets1)))
    idx = {k: i for i, k in enumerate(rows)}
    A = fmpz_mat(len(rows), len(columns) + len(targets1))
    for j, c in enumerate(columns + targets1):
        for w, v in c.items():
            A[idx[w], j] = v
    R, D, r = A.rref()
    piv = [next(j for j in range(R.ncols()) if R[i, j]) for i in range(r)]
    assert piv[-1] < len(columns)
    solutions = []
    labels = fields(n, d)
    for h, T0 in enumerate(targets1):
        # Certify the polynomial identity directly after clearing all constants.
        sol = {
            j: Fraction(int(R[i, len(columns) + h]), int(D))
            for i, j in enumerate(piv)
            if R[i, len(columns) + h]
        }
        den = lcm(*(x.denominator for x in sol.values()))
        answer = []
        got = Counter()
        for j, u in sol.items():
            c = int(u * den)
            answer.append([*labels[j], c])
            for row, value in columns[j].items():
                got[row] += c * value
        assert got == Counter({z: den * v for z, v in T0.items()})
        solutions.append(dict(denominator=den, terms=answer))
    return dict(n=n, columns=len(columns), rows=len(rows), rank=r, solutions=solutions)


if __name__ == "__main__":
    ranks = [independent(i) for i in range(3, 10)]
    ranks.extend(
        [
            independent(10, section=True),
            independent(7, augment=True),
            independent(8, augment=True),
        ]
    )
    print(
        json.dumps(
            dict(ranks=ranks, dual=[solve(n, 2) for n in (11, 12)]),
            separators=(",", ":"),
        )
    )
