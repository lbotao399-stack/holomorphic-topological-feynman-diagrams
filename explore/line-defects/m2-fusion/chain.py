"""Independent orientation and differential checks from exact exterior incidence."""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations, product
from math import comb


def sign(word):
    return (-1) ** sum(i > j for k, i in enumerate(word) for j in word[k + 1 :])


def orientation(omitted):
    # Difference one-forms on the two internal vertices. 0=t, 1=zbar, 2=wbar.
    rows = []
    for edge, miss in enumerate(omitted):
        for direction in range(3):
            if direction == miss:
                continue
            left = () if edge == 0 else ((1, 3 * (edge - 1) + direction),)
            right = () if edge == 2 else ((-1, 3 * edge + direction),)
            rows.append(left + right)
    total = 0
    for expansion in product(*rows):
        coeff = (-1) ** sum(omitted)
        monomial = []
        for c, i in expansion:
            coeff *= c
            monomial.append(i)
        if len(set(monomial)) == len(monomial):
            total += sign(monomial) * coeff
    return total


def mul(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return tuple(out)


def power(x, y, n):
    return tuple(comb(n, k) * x ** (n - k) * (y - x) ** k for k in range(n + 1))


@cache
def grad(f, p, r, k):
    m, n = f
    if f[k] == 0:
        return (0,)
    a = power(p[0], r[0], m - int(k == 0))
    b = power(p[1], r[1], n - int(k == 1))
    return tuple(f[k] * v for v in mul(a, b))


@cache
def weight(f, g, p, r):
    return sum(
        Q(2 * (-1) ** k * a * b, (i + 1) * (i + j + 2))
        for k in (0, 1)
        for i, a in enumerate(grad(f, p, r, k))
        for j, b in enumerate(grad(g, p, r, 1 - k))
        if a and b
    )


def value(f, p):
    return p[0] ** f[0] * p[1] ** f[1]


def add(f, g):
    return f[0] + g[0], f[1] + g[1]


def check():
    # Product slots x,y,(u,X,u'),(v,Y,v') to oriented edges then X,Y.
    assert sign((0, 2, 4, 5, 7, 1, 3, 6)) == 1
    nonzero = 0
    for omitted in product(range(3), repeat=3):
        expected = sign(omitted) if len(set(omitted)) == 3 else 0
        assert orientation(omitted) == expected
        nonzero += bool(expected)
    print("exterior triples", 3**3, "nonzero", nonzero)
    # Check the heat coefficient for arbitrary simplex ratios.
    tested = 0
    for u in product(range(1, 5), repeat=3):
        T = sum(u)
        rows = [
            (
                Q(-1, 2 * T),
                4 * (Q(u[0], T) - int(i == 0)),
                4 * (int(i == 2) - Q(u[2], T)),
            )
            for i in range(3)
        ]
        det = sum(
            orientation((i, j, k)) * rows[0][i] * rows[1][j] * rows[2][k]
            for i, j, k in permutations(range(3))
        )
        assert det / 4 == Q(-2, T)
        tested += 1
    print("oriented heat shape checks", tested)
    jets = [(m, n) for m in range(5) for n in range(5 - m)]
    tests = nonzero = reversed_sign_failures = 0
    for p, r in [((2, -1), (-2, 3)), ((0, 0), (1, 2)), ((1, -1), (1, -1))]:
        for f, g in product(jets, repeat=2):
            assert weight(f, g, p, r) == -weight(g, f, r, p)
        for f, g, h in product(jets, repeat=3):
            terms = (
                value(f, p) * weight(g, h, p, r),
                -weight(add(f, g), h, p, r),
                weight(f, add(g, h), p, r),
                -weight(f, g, p, r) * value(h, r),
            )
            assert sum(terms) == 0
            nonzero += any(terms)
            reversed_sign_failures += bool(sum(terms) - 2 * terms[1])
            tests += 1
    print(
        "twisted cocycle checks",
        tests,
        "active",
        nonzero,
        "one flipped term fails",
        reversed_sign_failures,
    )

    def c(n):
        return (-1) ** (n * (n - 1) // 2)

    for k, dim in product(range(10), repeat=2):
        assert c(k + dim) == (-1) ** (k * dim) * c(k) * c(dim)
        if k > 0:
            assert c(k) * (-1) ** (k + 1) == c(k - 1)
    print("cubical product signs", 100)


if __name__ == "__main__":
    check()
