"""Rational checks for the normal residue and the first scalar invariant."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, prod


def convolution(f, g):
    return [sum(f[i] * g[n - i] for i in range(n + 1)) for n in range(len(f))]


def pole():
    # Reversion of w=t+a*t² followed by differentiation.
    for a in (-2, 3, F(1, 5)):
        X = [0, 1]
        for n in range(2, 14):
            X.append(-a * sum(X[i] * X[n - i] for i in range(1, n)))
        assert [(n + 1) * X[n + 1] for n in range(13)] == [
            (-a) ** n * comb(2 * n, n) for n in range(13)
        ]
        assert all(X[n] + a * convolution(X, X)[n] == int(n == 1) for n in range(14))
    print("Rank-two residue coefficients through pole excess 12")


def modes(d):
    return [(i, j, d - i - j) for i in range(d + 1) for j in range(d + 1 - i)]


def inc(v, i, a=1):
    return tuple(x + a * int(j == i) for j, x in enumerate(v))


def add(*args):
    total = Counter()
    for f in args:
        total.update(f)
    return {m: c for m, c in total.items() if c}


def scale(k, f):
    return {m: v * k for m, v in f.items()}


def deriv(f, g):
    total = Counter()
    for ((i, a), p), ((j, b), q) in product(f.items(), g.items()):
        if b[i]:
            index = inc(tuple(x + y for x, y in zip(a, b, strict=True)), i, -1)
            total[j, index] += p * q * b[i]
    return total


def bracket(f, g):
    return add(deriv(f, g), scale(-1, deriv(g, f)))


def basis(d):
    for a in modes(d):
        for i in range(3):
            if a[i] == 0:
                yield {(i, a): 1}
    for a in modes(d - 1):
        for i in (1, 2):
            yield {(0, inc(a, 0)): a[i] + 1, (i, inc(a, i)): -a[0] - 1}


def div(f):
    h = Counter()
    for (i, a), v in f.items():
        if a[i]:
            h[inc(a, i, -1)] += v * a[i]
    assert not any(h.values())


def delta(m):
    return prod(m[i] - m[j] for i in range(3) for j in range(i))


def cubic(m):
    return prod(2 * m[i] - m[j] for i, j in permutations(range(3), 2))


def coefficient(m, c):
    return prod(m) ** 2 * delta(m) ** 2 * cubic(m) * (m[0] * c[1] - m[1] * c[0])


def toric(f):
    div(f)
    ans = tuple(f.get((i, inc((1, 1, 1), i)), 0) for i in range(3))
    assert sum(ans) == 0
    return ans


def solve(m, y):
    ans = {}
    for (i, a), v in y.items():
        mass = sum(q * w for q, w in zip(m, a, strict=True)) - m[i]
        ans[i, a] = F(v, mass)
    div(ans)
    return ans


def cubic_check():
    quad = [inc(u, i, -1) for u in modes(2) for i in range(3)]
    for m in permutations((1, 2, -3)):
        resonant = [
            q for q in quad if sum(x * y for x, y in zip(q, m, strict=True)) == 0
        ]
        assert len(resonant) == 1
        rem = tuple(1 - 2 * x for x in resonant[0])
        assert rem not in quad
    assert len({q for q in quad if min(q) == -1}) == 9
    for mu in (1, 2, -3):
        assert not any(
            sum(x * y for x, y in zip(q, (mu, mu, -2 * mu), strict=True)) == 0
            for q in quad
        )
    print(
        "Six distinct cubic resonances, no double pole, no quadratic repeated-root resonance"
    )


def nonlinear():
    m = (1, 5, -6)
    linear = {(i, inc((0, 0, 0), i)): v for i, v in enumerate(m)}
    y = {1: linear}
    for d in (2, 3, 4):
        y[d] = add(*(scale((i + 1) ** 2 - 13, x) for i, x in enumerate(basis(d))))
        div(y[d])
    z = solve(m, y[2])
    assert bracket(linear, z) == y[2]
    y4 = add(y[4], bracket(z, y[3]), scale(F(1, 3), bracket(z, bracket(z, y[2]))))
    c = toric(y4)
    value = coefficient(m, c)
    assert value
    for p in permutations(range(3)):
        sign = (-1) ** sum(i > j for k, i in enumerate(p) for j in p[k + 1 :])
        assert coefficient([m[i] for i in p], [sign * c[i] for i in p]) == value
    count = 0
    for d in (2, 3, 4):
        for x in basis(d):
            var = {i: bracket(x, y.get(i - d + 1, {})) for i in (2, 3, 4)}
            dz = solve(m, var[2])
            dv = add(
                var[4],
                bracket(dz, y[3]),
                bracket(z, var[3]),
                scale(
                    F(1, 3),
                    add(
                        bracket(dz, bracket(z, y[2])),
                        bracket(z, bracket(dz, y[2])),
                        bracket(z, bracket(z, var[2])),
                    ),
                ),
            )
            assert toric(dv) == (0, 0, 0)
            count += 1
    assert count == 74
    print(
        "Generic polynomial value", value, "and infinitesimal coordinate changes", count
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    pole()
    cubic_check()
    nonlinear()
