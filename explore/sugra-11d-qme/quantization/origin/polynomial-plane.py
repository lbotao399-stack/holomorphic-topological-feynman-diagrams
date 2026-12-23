"""Rational tests for the weighted Hamiltonian splitting and polynomial bound."""

import runpy
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path

base = runpy.run_path(str(Path(__file__).resolve().with_name("planar-ceiling.py")))
add, bracket, adjoint, boundary, falling = (
    base[key] for key in ("add", "bracket", "adjoint", "boundary", "falling")
)


def c(t):
    return F(comb(2 * t, t), 4**t)


def b(m, cut):
    return m * c(m - 2) * max(F(0), 1 - F(m - 2, cut + 1))


def central():
    for k in range(16, 81):
        a = sum(b(t + 2, k) / (t + 2) for t in range(1, k + 1))
        assert a + 1 == F((2 * k + 1) * (2 * k + 3), 3 * (k + 1)) * c(k)
        assert (a + 1) ** 2 >= F(4 * k, 9) and a * a <= k
        for t in range(1, k + 1):
            assert F(1, 4 * t) <= c(t) ** 2 <= F(1, 3 * t + 1)
            assert b(t + 2, k) ** 2 <= k
    print("Central binomial sum and bounds through cutoff 80")


def split(vec, cut):
    out = {}
    for word, coef in vec.items():
        for n, (m, i) in enumerate(word):
            for p in range(3, m):
                q = m + 2 - p
                for r in range(p + 1):
                    a = i + 1 - r
                    w = word[:n] + ((q, a), (p, r)) + word[n + 1 :]
                    v = adjoint(q, a, p, r)
                    add(out, w, coef * (-1) ** n * v * (b(q, cut) + b(p, cut)) / 2)
    return out


def direct(word, cut):
    out = boundary(split({word: 1}, cut))
    for w, x in split(boundary({word: 1}), cut).items():
        add(out, w, x)
    return out


def one(m, cut):
    return sum((m + 2) * m * m * b(q, cut) / q / (m + 2 - q) for q in range(3, m))


def pairs(word, cut):
    out = {}
    add(out, word, sum(one(m, cut) for m, i in word))
    for a, d in combinations(range(len(word)), 2):
        rem = word[:a] + word[a + 1 : d] + word[d + 1 :]
        m, i = word[a]
        j, l = word[d]
        sign = (-1) ** (a + d - 1)
        for p in range(3, m + j - 2):
            k = m + j - p
            for r in range(max(0, i + l - k), min(p, i + l) + 1):
                t = i + l - r
                x = sign * bracket(m, i, j, l) * adjoint(p, r, k, t) / 2
                add(out, ((p, r), (k, t)) + rem, x * (b(p, cut) + b(k, cut)))
        for u, v, z, y, f in ((m, i, j, l, sign), (j, l, m, i, -sign)):
            for p in range(3, u):
                q = u - p + 2
                for r in range(p + 1):
                    t = v + 1 - r
                    x = f * adjoint(q, t, p, r) * bracket(q, t, z, y)
                    add(
                        out,
                        ((p, r), (q + z - 2, t + y - 1)) + rem,
                        x * (b(q, cut) + b(p, cut)),
                    )
    return out


def weighted():
    letters = [(3, 1), (3, 3), (4, 1), (4, 2), (5, 4), (6, 2), (7, 0)]
    count = 0
    for cut in (3, 16):
        for h in (1, 2, 3, 4):
            for w in combinations(letters, h):
                assert direct(w, cut) == pairs(w, cut)
                count += 1
    print("Weighted splitting on exterior monomials", count)


def identities():
    count = 0
    for L in range(6, 29):
        for m in range(3, L - 2):
            j = L - m
            for p in range(3, m):
                k = L - p
                for s in range(2, min(p, j) + 1):
                    C = s * (L - s + 1)
                    v = F(1)
                    for i in range(p, m):
                        v *= 1 - F(C, (i + 1) * (L - i))
                    A2 = F(falling(p, s) * falling(j, s), falling(m, s) * falling(k, s))
                    assert v == A2
                    x = F((m - p) * L, m * k)
                    assert v * F(m * k, p * j) ** 2 <= (1 - x) ** (s - 2)
                    count += 1
        for p in range(3, L - 2):
            k = L - p

            # Multiplying the s=1 component by 4 sqrt(m j p k) / L
            # leaves a rational reflection identity for the b_p term.
            def diff(m, L=L, p=p, k=k):
                initial = (L - 2) ** 2 - 2 * m * k * int(p < m)
                correction = L * (p - 4) + 4 + 2 * m * k * int(m <= p)
                return initial - correction

            for m in range(3, L - 2):
                assert diff(m) + diff(L - m) == 0
    print("Product kernel checks", count, "and s=1 reflection through degree 28")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    central()
    weighted()
    identities()
