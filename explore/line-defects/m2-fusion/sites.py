"""Exact tests for GRZ (A3),(5.4) with symmetrized products."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb


def word_product(a, b):
    ans = defaultdict(int)
    for x, c in a.items():
        for y, d in b.items():
            ans[x + y] += c * d
    return ans


def accumulate(a, b, weight=1):
    for x, c in b.items():
        a[x] += weight * c
    return a


def bracket(a, b):
    return accumulate(word_product(a, b), word_product(b, a), -1)


def trace(a, b):
    ans = defaultdict(int)
    for w, c in word_product(a, b).items():
        ans[min(w[i:] + w[:i] for i in range(len(w)))] += c
    return ans


def quadratic(m, n, x, y, u, w, p, r):
    def moment(d):
        return F(p ** (d + 1) - r ** (d + 1), (d + 1) * (p - r))

    left = (moment(m) * p**n - moment(m + n)) / (p - r)
    right = (moment(m + n) - moment(m) * r**n) / (p - r)
    ans = defaultdict(F)
    accumulate(ans, trace(bracket(u, y), bracket(w, x)), left)
    accumulate(ans, trace(bracket(u, x), bracket(w, y)), right)
    return ans


def test_jacobi(max_degree=15):
    x, y, z, u, w = [{c: 1} for c in "XYZuw"]
    count = 0
    for m in range(max_degree + 1):
        for n in range(max_degree + 1 - m):
            for p in range(2, max(1, m + n) + 2):
                # Homogeneous degree m+n-1. At r=1 these values suffice.
                r = 1

                def q(i, j, a, b, p=p, r=r):
                    return quadratic(i, j, a, b, u, w, p, r)

                def act(l, b, d, c, p=p, r=r):
                    result = defaultdict(F)
                    accumulate(
                        result, quadratic(0, l, x, b, bracket(c, u), w, p, r), p**d
                    )
                    accumulate(
                        result, quadratic(0, l, x, b, u, bracket(c, w), p, r), r**d
                    )
                    return result

                jacobi = q(0, m + n, x, bracket(y, z))
                accumulate(jacobi, q(m, n, bracket(x, y), z), -1)
                accumulate(jacobi, q(n, m, bracket(x, z), y))
                accumulate(jacobi, act(m, y, n, z), -1)
                accumulate(jacobi, act(n, z, m, y))
                assert not any(jacobi.values()), (m, n, p, jacobi)
                dual = q(m, 1, x, y)
                accumulate(dual, q(0, m + 1, y, x), -F(1, m + 1))
                assert not any(dual.values())
                count += 1
    print("Cyclic words in Jacobi and A2 checks:", count)


def test_colours(k):
    # Matrix units. Each entry is exact. Noncommuting products stay ordered.
    pairs = list(product(range(k), repeat=2))
    units = {(i, j): tuple(int((i, j) == xy) for xy in pairs) for i, j in pairs}
    eye = tuple(int(i == j) for i, j in pairs)

    def plus(*ms):
        return tuple(map(sum, zip(*ms)))

    def scale(s, x):
        return tuple(s * a for a in x)

    def mul(x, y):
        return tuple(
            sum(x[i * k + l] * y[l * k + j] for l in range(k)) for i, j in pairs
        )

    def comm(x, y):
        return plus(mul(x, y), scale(-1, mul(y, x)))

    def tr(x):
        return sum(x[i * k + i] for i in range(k))

    def traceless(x):
        return plus(x, scale(-F(tr(x), k), eye))

    def pair(x, y):
        return tr(mul(x, y))

    def anticom(x, y):
        return plus(mul(x, y), mul(y, x))

    def rescale(x, c):
        return plus(traceless(x), scale(c * F(tr(x), k), eye))

    # Physical parameters with both sheets evaluated away from the origin.
    eps2, e = F(3), F(6)
    eps1 = (e**2 / eps2 - eps2) / k
    eps3 = -k * eps1 - eps2
    alpha = eps2 / 2 + k * eps1 / 4
    assert 4 * alpha**2 == e**2 + (k * eps1 / 2) ** 2
    for x, y in product(units.values(), repeat=2):
        # Divide the A3 coefficient by n. The weight sum is n/2.
        linear = plus(scale(-eps3 / 2, anticom(x, y)), scale(-eps1 * tr(y), x))
        for i, j in pairs:
            h, d = units[i, j], units[j, i]
            linear = plus(
                linear,
                scale(eps1 / 4, comm(mul(comm(x, y), h), d)),
                scale(eps1 / 2, comm(mul(x, h), mul(y, d))),
                scale(-eps1 / 2, comm(mul(mul(x, y), h), d)),
            )
        closed = plus(
            scale(alpha, anticom(x, y)),
            scale(-eps1 * tr(y) / 2, x),
            scale(-eps1 * tr(x) / 2, y),
            scale(eps1 * pair(x, y) / 2, eye),
        )
        assert linear == closed
    count = 0
    for (i, j), u, v in product(pairs, units.values(), units.values()):
        x = units[i, j]
        # PDF p. 71 has E_j^l ⊗ E_l^i - E_l^i ⊗ E_j^l.
        grz = sum(
            pair(u, units[l, j]) * pair(v, units[i, l])
            - pair(u, units[i, l]) * pair(v, units[l, j])
            for l in range(k)
        )
        assert grz == pair(x, comm(u, v))
        for z in (e, -e):
            a, b, c = rescale(x, z / eps2), rescale(u, eps2 / z), rescale(v, eps2 / z)
            grz_h = alpha * pair(a, anticom(b, c)) + eps1 / 2 * (
                tr(b) * pair(a, c) + tr(c) * pair(a, b) - tr(a) * pair(b, c)
            )
            X, U, V = map(traceless, (x, u, v))
            physical_h = alpha * pair(X, anticom(U, V)) + z / k * (
                tr(x) * pair(U, V)
                + tr(u) * pair(X, V)
                + tr(v) * pair(X, U)
                + F(tr(x) * tr(u) * tr(v), k)
            )
            assert grz_h == physical_h
            count += 1
    print(
        f"K={k} ordered A3 colours {k**4}, first-jet signs {k**6}, physical H {count}"
    )


def test_cubic(degree=40):
    # Extract W^(-i-j-k-2) p^i r^j y^k before performing any integral.
    def coeff(n, k):
        return (-1) ** k * (n + 1) * comb(n + k + 1, k)

    count = 0
    for i in range(degree + 1):
        for j in range(degree + 1 - i):
            for k in range(degree + 1 - i - j):
                total = F(i + 1, i + j + 2) * coeff(i + j, k)
                if j == 0:
                    total -= coeff(i, k)
                else:
                    total -= sum(
                        coeff(i, k - l) * (-1) ** l * comb(j - 1 + l, l)
                        for l in range(k + 1)
                    )
                target = -((-1) ** k) * F(i + 1, i + j + 2) * comb(i + j + k + 1, k)
                assert total == target, (i, j, k, total, target)
                count += 1
    print(f"Ordered cubic coefficients through total degree {degree}:", count)


if __name__ == "__main__":
    test_jacobi()
    test_colours(2)
    test_colours(3)
    test_cubic()
