"""Exact marked single-turn values, plus direct gamma-series enclosures."""

from fractions import Fraction as Q
from functools import cache
from itertools import permutations
from math import factorial, isqrt, prod
import json

from fixed_marked import rise, terminal
from static import structure
from tri import tri, star


@cache
def harmonic(n):
    return sum((Q(1, j) for j in range(1, n + 1)), Q())


@cache
def S(j):
    if j == 1:
        return Q(-4), Q(1, 2)
    k = j - 1
    x, y = S(k)
    return ((2 * k - 3) * (x - Q(2, 3 * k)) + Q(4, 3)) / (2 * k), (2 * k - 3) * y / (
        2 * k
    )


def residues(p):
    poles = [1] + list(range(4, p + 8))

    def pair(t, omit=None):
        r = Q(rise(t - p + 1, p - 1), prod(t + k for k in range(4, p + 8) if k != omit))
        return (Q() if omit == 1 else r * (t + 2) * (t + 3) / 2), (
            -r if omit == 1 else -r / (t + 1)
        )

    data = {j: pair(-j, j) for j in poles}
    assert sum(b for a, b in data.values()) == 0
    for n in range(p + 6):
        assert all(
            sum(v[i] / (n + j) for j, v in data.items()) == pair(n)[i] for i in (0, 1)
        )
    u, v = pair(0)
    x, y = -Q(2, 3) * u - v, Q()
    for j, (a, b) in data.items():
        c, d = S(j)
        x += c * a - b * harmonic(j - 1)
        y += d * a
    return tuple(t * 2 * p * (p + 7) for t in (x, y))


def atan(t, n):
    return sum(Q((-1) ** j, (2 * j + 1) * t ** (2 * j + 1)) for j in range(n))


PI2 = [(4 * (atan(2, j) + atan(3, j))) ** 2 for j in (60, 61)]


def direct(p, N=131072):
    # Fixed-point outward recurrence of (6), with positive coefficients.
    q = 1 << 130
    pre = Q(p * (p + 7) * factorial(p + 3) * factorial(p - 1), 2 * factorial(2 * p + 3))
    a = Q(factorial(p), 16 * rise(Q(1, 2), p + 4))

    def lo(x):
        return x.numerator // x.denominator

    def hi(x):
        return -lo(-x)

    L, U = lo(q * pre), hi(q * pre)
    c, d = lo(q * a), hi(q * a)
    low = high = 0
    for t in range(p, N + 1):
        D = (2 * t + 2) * (2 * t + 4) * (2 * t + 5) * (2 * t + 6) * (2 * t + 7)
        low += L * max(0, c - (8 * q + D - 1) // D)
        high += U * (d - 8 * q // D)
        # Paired rise factors, without reducing common denominators.
        x = (2 * t + 9) * (t + 4) ** 2 * t
        y = (t - p + 1) * (t + 2) * (2 * t + 5) * (t + p + 8)
        L = L * x // y
        U = (U * x + y - 1) // y
        c = c * (2 * t + 2) // (2 * t + 9)
        d = (d * (2 * t + 2) + 2 * t + 8) // (2 * t + 9)
    tail = Q(32 * p * (p + 7), 7 * N**3 * isqrt(N))
    return Q(low, q * q), Q(high, q * q) + tail


def evaluate(p):
    x, y = residues(p)
    u, v = direct(p)
    bounds = sorted(x + y * t for t in PI2)
    assert 0 < u < bounds[0] < bounds[1] < v
    scale = 10**15
    floor = int(scale * u)
    ceiling = 1 + int(scale * v)
    assert ceiling - floor <= 4
    a = terminal(p, 2)
    return dict(
        prefix=p,
        positive_single=[str(a * x), str(a * y)],
        ratio_open_times_1e15=[floor, ceiling],
    )


def disks(p):
    def face(T, sites):
        return next(f for f in T if set(f) == set(sites))

    def canonical(T):
        mark = p + 4

        def key(perm):
            m = [0, 1, 2, *perm, mark]
            return tuple(sorted(tuple(sorted(m[x] for x in f)) for f in T))

        return min(key(perm) for perm in permutations(range(3, mark)))

    def generate(A, B, C):
        T = ((0, 1, 2),)
        for i in range(p):
            T = star(T, face(T, (A, B, C)), i + 3)
            A = i + 3
        T = star(T, face(T, (A, B, C)), p + 3)
        return star(T, face(T, (A, p + 3, C)), p + 4)

    # The marked terminal is unique within this chain.
    targets = {canonical(generate(*u)) for u in permutations(range(3))}
    assert len(targets) == 6
    result = []
    for i, T in enumerate(tri(p + 2)):
        sizes, marks = structure(T)
        if not marks or max(sizes) > 1:
            continue
        assert len(marks) == 1
        m = marks[0]
        P = list(range(p + 5))
        P[m], P[-1] = P[-1], P[m]
        changed = [tuple(P[v] for v in f) for f in T]
        if canonical(changed) in targets:
            result.append([i, m])
    assert len(result) == 6
    return result


def transforms():
    for j in range(1, 41):
        w = Q(j, 43)
        k = Q(j + 2, 57)
        b = w + (1 - w) * k
        P = w * (1 - k) / k
        X = Q(43 - j, 58)
        t = Q(j, 52)
        beta = k * (1 - b) / (b * (1 - k))
        x = beta * t + (1 - beta) * X
        s = b * x + (1 - b) * t
        assert s == w * X + (1 - w) * t
        total = (b * b * x * (1 - x) / k + (1 - b) ** 2 * t * (1 - t) / (1 - k)) / (
            s * s
        )
        assert total + 1 == (s + P * w * X * (1 - X)) / s**2
        jac = (1 - beta) ** 3 * (1 - b) * (1 - k) * w / (w + P) ** 2
        assert jac**2 / (k * (1 - k)) == w * (1 - w) ** 2 * P**3 / (1 + P) ** 6
    return 40


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                values=[evaluate(p) for p in range(1, 9)],
                marked_indices=disks(4),
                continuation_checks=transforms(),
            ),
            indent=2,
        )
    )
