"""Exact checks of harmonic orbits, the marked octahedron and two-vertex laws."""

from functools import cache
from fractions import Fraction as Q
from itertools import combinations, product
from math import factorial, comb, prod
from hashlib import sha256
import json

from flint import fmpq_mat as M
import tri


def diagonal(v):
    return M([[z * int(i == j) for j in range(len(v))] for i, z in enumerate(v)])


def chart():
    rows = sha256()
    ids = 0
    for T in tri.tri(6):
        E = tri.diags(T)
        t = [k * k + k + 1 for k in range(len(E))]
        d = [2, 5, 7]
        C = M([[int(a == i) - int(b == i) for a, b in E] for i in range(9)])
        S = M([[abs(int(x)) for x in row] for row in C.tolist()[3:]])

        def metric(v):
            L = (C * diagonal(v) * C.transpose()).tolist()[3:]
            N = M([row[3:] for row in L])
            Y = N.solve(-M([row[:3] for row in L]))
            return N, Y

        N, Y = metric(t)
        r2 = [N[i, i] for i in range(6)]
        I = diagonal([1] * 18)
        jac = I - S.transpose() * diagonal([1 / x for x in r2]) * S * diagonal(t) / 2
        delta = jac.det()
        assert 64 * delta * prod(r2) == N.det()
        d.extend((Y * M([[j] for j in d])).entries())
        P, Z = metric([d[i] * d[j] * w for (i, j), w in zip(E, t, strict=True)])
        assert P == diagonal(d[3:]) * N * diagonal(d[3:])
        assert diagonal(d[3:]) * Z == Y * diagonal(d[:3])
        rows.update(f"{delta} {P.det()}\n".encode())
        ids += 1
    assert ids == 2530
    return dict(count=ids, digest=rows.hexdigest())


def octahedron():
    import sympy as s

    z, u = s.symbols("z u")
    f = lambda x: x**2 / (2 - x) ** 3
    a = 3 + z
    half = s.apart(f(2 - u) * f(2 - a + u), u)
    b = [s.factor(half.coeff(u, -k)) for k in (1, 2, 3)]
    assert not s.cancel(
        half - sum(c * (u ** (-k) + (a - u) ** (-k)) for k, c in enumerate(b, 1))
    )
    R = (
        2
        * f(z)
        * (
            b[1] * (1 / (z + 1) - s.Rational(1, 2))
            + b[2] / 2 * ((1 / (z + 1)) ** 2 - s.Rational(1, 4))
        )
    )
    S = s.apart(2 * f(z) * b[0], z)
    c = S.coeff(1 / (z + 3))
    H = s.integrate(s.apart(S - c * (1 / (z + 3) - 1 / (z - 2)), z), z)
    assert H.is_rational_function(z)
    V = s.apart(R + H / (1 + z), z)
    ans = s.expand_log(s.integrate(V, (z, 0, 1)) - H.subs(z, 0) * s.log(2), force=True)
    assert s.expand(ans + s.Rational(217, 2500) - s.Rational(847, 9375) * s.log(2)) == 0
    assert c == s.Rational(1354, 15625)
    return dict(simple=str(c), elementary=str(ans), inner=list(map(str, b)))


@cache
def rising(a, k):
    return prod(a + j for j in range(k))


@cache
def beta(a, b, i, j):
    return Q(rising(a, i) * rising(b, j), rising(a + b, i + j))


@cache
def pos(a, b, c, l, m):
    # u_A^a u_B^b u_C^c t^l (1-t)^m under the actual B-away-from-A motion.
    return sum(
        comb(b, i)
        * comb(c, j)
        * beta(Q(1, 2), 3, i + j, a + b + c - i - j)
        * Q(
            2 * factorial(a) * factorial(b - i) * factorial(c - j),
            factorial(2 + a + b + c - i - j),
        )
        * beta(2, 1, l + i, m + j)
        for i, j in product(range(b + 1), range(c + 1))
    )


@cache
def weighted(k, p, q):
    x, y, w, g, r = k
    a, b, c = p
    d, e, f = q
    return sum(
        comb(e, i)
        * comb(f, j)
        * beta(Q(1, 2), Q(5, 2), w + d + i + j, g + r + e + f - i - j)
        * pos(w + g + r + a + d, x + b + i, y + c + j, g + e - i, r + f - j)
        for i, j in product(range(e + 1), range(f + 1))
    )


def exponents(n, m):
    if n == 1:
        yield (m,)
    else:
        for j in range(m + 1):
            for rest in exponents(n - 1, m - j):
                yield (j, *rest)


def two():
    stream = sha256()
    z = (0, 0, 0)
    count = 0
    for d in range(5):
        for k in exponents(5, d):
            x, y, w, g, r = k
            u = 3 + x + y + g + r
            v = 3 + w + g + r
            alpha = (1 + w + g + r, 3 + x + g, 2 + y + r)
            assert u + v == sum(alpha)
            mass = weighted(k, z, z)
            for n in range(5):
                for a in exponents(3, n):
                    value = 0
                    for p in product(*(range(j + 1) for j in a)):
                        q = tuple(i - j for i, j in zip(a, p))
                        value += (
                            prod(map(comb, a, p))
                            * beta(u, v, sum(p), sum(q))
                            * weighted(k, p, q)
                        )
                    assert value * rising(u + v, n) == mass * prod(
                        map(rising, alpha, a)
                    )
                    stream.update(f"{k} {a} {-value/20}\n".encode())
                    count += 1
    assert count == 4410
    return dict(count=count, digest=stream.hexdigest())


def dual():
    # All subsets including zero. Use all monomials of exactly k since the shares sum to one.
    counts = [0] * 4
    for b in [(6,) * 3, (13, 9, 8)]:
        n = sum(b)
        motion = list(exponents(3, 1))
        alpha = [
            tuple(i + j - k for i, j, k in zip(b, A, B))
            for A, B in product(motion, repeat=2)
            if A != B
        ]

        def row(a, P):
            return [Q(prod(map(rising, a, p)), rising(n, sum(p))) for p in P]

        for k in range(4):
            P = list(exponents(3, k))
            for s in range(1, 7):
                for subset in combinations(alpha, s):
                    assert M(
                        [[str(q) for q in row(a, P)] for a in subset]
                    ).rank() == min(s, 1 + 2 * k)
                    counts[k] += 1
    return counts


if __name__ == "__main__":
    print(
        json.dumps(
            dict(two=two(), dual=dual(), charts=chart(), octahedron=octahedron()),
            indent=2,
        )
    )
