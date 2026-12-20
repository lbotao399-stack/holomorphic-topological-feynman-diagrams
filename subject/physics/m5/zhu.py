"""Miura Zhu characters from independent Laurent, polynomial and path calculations.

Python 3 with SymPy. Enable assertions. Fractions for all path and scalar
calculations. The modular ranks are lower bounds. The small Hilbert
presentations are calculated independently over the rationals.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, pairwise
from math import comb, factorial, gcd

PRIME = 1009


def falling(p, n):
    result = 1
    for i in range(n):
        result *= p - i
    return result


def choose(p, n):
    return Q(falling(p, n), factorial(n))


def ordinary(roots):
    # Coefficients of prod(p+root) on the descending falling-factorial basis.
    v = [1]
    for k, r in enumerate(roots):
        out = v + [0]
        for i, c in enumerate(v):
            out[i + 1] += c * (r + k - i)
        v = out
    return v


def fractional(beta, a, order):
    # Right ordered operator applied to the jets of beta_j/z. On z^(-r)
    # the Leibniz term of order h contributes (-r)_falling_h.
    result = [1] + [0] * order
    for charge in reversed(beta):
        if not charge and result == [1] + [0] * order:
            continue
        out = [0] * (order + 1)
        for k in range(order + 1):
            f = choose(a, k) * falling(a * charge, k)
            if not f:
                continue
            for r, v in enumerate(result[: order + 1 - k]):
                if not v:
                    continue
                term = f * v
                out[k + r] += term
                if not r:
                    continue
                for h in range(1, order + 1 - k - r):
                    term *= (a - k - h + 1) * (-r - h + 1) / h
                    out[k + r + h] += term
        result = out
    return result


def necklaces(n, m):
    # The letter 1 is an up step, zero is a down step.
    length = n + m
    result = []
    for labels in combinations(range(length), n):
        word = tuple(0 if j in labels else 1 for j in range(length))
        if all(word < word[k:] + word[:k] for k in range(1, length)):
            result.append(word)
    assert len(result) * (n + m) == comb(n + m, n)
    return result


def path(N, M, cycles):
    a = Q(M, N)
    down, up = [], []
    for i, steps in enumerate(cycles):
        # Separate the cycles before removing the common translation.
        x = start = Q(5 * (M + N) * i)
        for direction in steps:
            if direction:
                x += 1
                up.append(x)
            else:
                down.append(x)
                x -= a
        assert x == start
    assert len(set(down + [v - 1 for v in up])) == M + N
    assert Counter(down + [v - 1 for v in up]) == Counter(up + [v - a for v in down])
    shift = -a * Q(N - 1, 2) - sum(down) / N
    B = tuple(sorted(t + shift for t in down))
    R = tuple(sorted(t + shift for t in up))
    assert sum(R) == -Q(M * (M - 1), 2)
    return B, R


def check_path(N, M, cycles):
    a = Q(M, N)
    B, R = path(N, M, cycles)
    beta = [v / a + N - j for j, v in enumerate(B, 1)]
    dual = [v + M - j for j, v in enumerate(R, 1)]
    assert sum(beta) == sum(dual) == 0
    generators = ordinary([b / a for b in B])
    target = ordinary(R)
    assert fractional(beta, a, M + N) == target + [0] * N
    assert fractional(dual, 1 / a, M + N) == generators + [0] * M
    # The two stress tensors agree without requiring any rescaling.
    weight = -generators[2] * a * a / (a + 1) if N >= 2 else 0
    assert weight == (-target[2] / (a * (a + 1)) if M >= 2 else 0)
    assert weight == sum((b - sum(B) / N) ** 2 for b in B) / (2 * (a + 1)) - N * (
        N * N - 1
    ) * a * a / (24 * (a + 1))
    return tuple(generators[2:]), weight


def hilbert(N, M):
    degree = (N - 1) * (M - 1)
    coeff = [1] + [0] * degree
    for k in range(2, N + 1):
        for j in range(k, degree + 1):
            coeff[j] += coeff[j - k]
    for k in range(M + 1, M + N):
        for j in range(degree, k - 1, -1):
            coeff[j] -= coeff[j - k]
    assert coeff == coeff[::-1]
    return coeff


def monomials(weight, limit, lower=2):
    if not weight:
        yield ()
    for k in range(lower, min(weight, limit) + 1):
        for tail in monomials(weight - k, limit, k):
            yield (k,) + tail


def mod(q):
    return q.numerator * pow(q.denominator, -1, PRIME) % PRIME


def ranks(points, N, M):
    points = [[mod(z) for z in row] for row in points]
    pivots = {}
    increments = []
    for weight in range((N - 1) * (M - 1) + 1):
        start = len(pivots)
        for indices in monomials(weight, N):
            row = [1] * len(points)
            for j in indices:
                row = [x * y[j - 2] % PRIME for x, y in zip(row, points)]
            for i, val in enumerate(row):
                if not val:
                    continue
                if i not in pivots:
                    inv = pow(val, -1, PRIME)
                    pivots[i] = [inv * x % PRIME for x in row]
                    break
                for j in range(i, len(row)):
                    row[j] = (row[j] - val * pivots[i][j]) % PRIME
        increments.append(len(pivots) - start)
    assert increments == hilbert(N, M)
    assert len(pivots) == len(points)


def coprime(N, M):
    words = necklaces(N, M)
    points = []
    weights = []
    for word in words:
        coordinates, h = check_path(N, M, [word])
        points.append(coordinates)
        weights.append(h)
    assert len(points) == len(set(points))
    ranks(points, N, M)
    low = -Q((N * N - 1) * (M * M - 1), 24 * (N + M))
    assert min(weights) == low and max(weights) == 0
    assert weights.count(0) == weights.count(low) == 1
    central = N - 1 - Q((N * N - 1) * M * M, N + M)
    assert central - 24 * low == Q((N - 1) * (M - 1), N + M)
    print(
        "coprime",
        N,
        M,
        "points",
        len(points),
        "min",
        low,
        "max",
        max(weights),
        "full comparisons",
        len(words),
    )
    if (N, M) in [(2, 3), (3, 4)]:
        print("weights", " ".join(map(str, sorted(weights))))


def several(N, M):
    g = gcd(N, M)
    words = necklaces(N // g, M // g)
    points = []
    for batch in combinations_with_replacement(words, g):
        coords, _ = check_path(N, M, batch)
        points.append(coords)
    assert len(points) == len(set(points)) == comb(g + len(words) - 1, g)
    print(
        "gcd",
        N,
        M,
        "cycles",
        g,
        "families",
        len(points),
        "full comparisons",
        len(points),
    )


def direct():
    # Distinct transverse slopes, no assumed closure equations.
    for N, M in [(2, 3), (3, 4), (4, 6), (4, 8), (6, 2)]:
        a = Q(M, N)
        beta = [Q(1, 7), Q(-1, 7)] + [0] * (N - 2)
        f = fractional(beta, a, N + M + 2)
        assert (not any(f[M + 1 :])) == (M % N == 0)
        B = [a * (v + j - N) for j, v in enumerate(beta, 1)]

        def symbol(x, f=f, M=M, N=N, B=B, a=a):
            G = sum(f[j] * falling(x, M - j) for j in range(M + 1))
            for r in range(1, len(f) - M):
                G += Q(f[M + r], falling(x + r, r))
            if M % N == 0:
                assert G == product(falling(x + b, int(a)) for b in B)
            return G

        # The discarded tail has order at most -N-3. The two leading
        # contributions to the defect cancel, leaving order at most -4.
        # Clearing the factors x,...,x+N+2 gives degree at most N-1.
        values = []
        for x in range(1, 4 * N + 2 * M + 5):
            defect = symbol(x) * product(x + b - a for b in B) - symbol(
                x - 1
            ) * product(x + b for b in B)
            values.append(falling(x + N + 2, N + 3) * defect)
        for _ in range(N):
            values = [b - a0 for a0, b in pairwise(values)]
        assert not any(values)
    print(
        "generic neutral momenta: both integer truncations and forbidden nonintegral tests pass"
    )


def product(values):
    v = 1
    for x in values:
        v *= x
    return v


def nonreduced():
    import sympy as s

    x, u, v, w = s.symbols("x u v w")
    p = x**4 + u * x * x + v * x + w
    q = x**6

    def move(f, d):
        return f.subs(x, x + d)

    def residual(f):
        return s.Poly(
            move(f, Q(1, 2)) * move(p, -Q(3, 4)) - move(f, -Q(1, 2)) * move(p, Q(3, 4)),
            x,
        )

    for j in range(2, 7):
        y = s.Symbol("y")
        row = residual(q + y * x ** (6 - j)).nth(9 - j)
        coefficient = s.expand(row).coeff(y)
        assert coefficient == -j
        q += row.subs(y, 0) / j * x ** (6 - j)
    left = residual(q)
    assert left.degree() <= 2
    r = 8 * u + 5
    A = 16 * u**2 + 40 * u + 21 - 64 * w
    expected = [
        v * A,
        v * (r + 16 * v * v),
        A**2 + 40 * A - 16 * (r + 10) * (r + 16 * v * v),
    ]

    def basis(forms):
        return s.groebner(forms, w, v, u, domain=s.QQ).polys

    assert basis([left.nth(i) for i in range(3)]) == basis(expected)
    # Highest symbols from the independently computed fractional power.
    E = u * x * x + v * x**3 + w * x**4
    f = s.Poly(sum(choose(Q(3, 2), i) * E**i for i in range(5)), x)
    H = 4 * w - u**2
    assert basis([f.nth(i) for i in (7, 8, 9)]) == basis(
        [v * H, H**2 - 8 * u * v * v, v**3]
    )
    print("4,6 exact Zhu and C2 ideals over rationals pass")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for N, M in [(1, 3), (2, 3), (2, 5), (3, 4), (3, 5), (4, 5), (5, 6), (5, 7)]:
        coprime(N, M)
    for N, M in [(2, 2), (2, 4), (4, 6), (6, 4), (6, 8), (6, 9)]:
        several(N, M)
    direct()
    nonreduced()
