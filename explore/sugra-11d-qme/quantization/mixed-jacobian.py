"""Cubic Jacobian linearization and independent bare moment vector fields."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import factorial, prod


@cache
def reduce_term(j, r):
    # Remainder of q^j y^r at q=R-zy-y^3 in the two rows 1,y.
    if not j and r < 2:
        return {(0, 0, r): F(1)}
    out = defaultdict(F)
    if j:
        m = F(2 * j - 1, 2 * j + 2 * r + 1)
        for (i, k, l), value in reduce_term(j - 1, r).items():
            out[i, k + 1, l] += m * value
        for key, value in reduce_term(j - 1, r + 3).items():
            out[key] += 2 * m * value
    else:
        n = r - 2
        if n:
            for (i, k, l), value in reduce_term(0, n - 1).items():
                out[i, k + 1, l] += F(2 * n, 2 * n + 3) * value
        for (i, k, l), value in reduce_term(0, n).items():
            out[i + 1, k, l] -= F(2 * n + 1, 2 * n + 3) * value
    return dict(out)


def jacobian(j, r):
    out = defaultdict(F)
    for (i, k, l), value in reduce_term(j, r).items():
        if l == 0 and k:
            out[i, k - 1] += (1 + 2 * j) * k * value
        elif l == 1 and i:
            out[i - 1, k] -= (1 + 2 * j) * i * value
    return dict(out)


@cache
def rising(n):
    return F(prod(3 + 2 * i for i in range(n)), 2**n)


@cache
def coefficient(j, r, n):
    return F(3, 2) * (-1) ** n * factorial(r) * rising(j + n - 1) / rising(j + r)


@cache
def moment(r, m):
    n = r // 3
    if n <= 0 or r != 3 * n or m != 2 * n + 1:
        return F(0)
    return coefficient(m - r, r, n) / factorial(n)


def action(p, s, r, m):
    return -s * (r + 1) - p * (m + F(1, 2))


def variation(p, s, j, r):
    m = j + r
    value = action(p, s, r + p - 1, m - s + 1) * moment(r + p - 1, m - s + 1)
    for a in range(2):
        l = 2 * ((p - a) // 3) + s
        if not l:
            continue
        other = moment(r + a - 1, m - l + 1)
        if other:
            h0 = (
                action(p, s, p - a, l - s + 1)
                * moment(p - a, l - s + 1)
                / (l + F(3, 2) * a)
            )
            value += action(a, l, r + a - 1, m - l + 1) * h0 * other
    return value


def bare(p, s, inputs):
    # Invert the differential of the commuting coordinate change in increasing r.
    values = {}
    for j, r in inputs:
        value = variation(p, s, j, r)
        for k in range(1, (r - 2) // 3 + 1):
            value -= coefficient(j, r, k + 1) * values[j + k, r - 3 * k] / factorial(k)
        values[j, r] = value / coefficient(j, r, 1)
    return [values[key] for key in inputs]


def rank(rows):
    pivots = {}
    for v in rows:
        for i, x in enumerate(v):
            if not x:
                continue
            if i not in pivots:
                pivots[i] = [a / x for a in v]
                break
            for j, y in enumerate(pivots[i]):
                v[j] -= x * y
    return len(pivots)


if __name__ == "__main__":
    entries, constraints, invariants = 0, 0, 0
    for m in range(1, 61):
        inputs = [(j, m + 3 - 3 * j) for j in reversed(range((m + 1) // 3 + 1))]
        basis = [
            (i, (m - 2 * i) // 3) for i in range(m // 2 + 1) if (m - 2 * i) % 3 == 0
        ]
        fields = [
            (p, (m + 5 - 2 * p) // 3)
            for p in range(2, (m + 5) // 2 + 1)
            if (m + 5 - 2 * p) % 3 == 0
        ]
        rows = [jacobian(*key) for key in inputs]
        forms = [[row.get(key, F(0)) for row in rows] for key in basis]
        vectors = [bare(*field, inputs) for field in fields]
        for form in forms:
            for v in vectors:
                assert sum(x * y for x, y in zip(form, v)) == 0
                constraints += 1
        assert rank(forms) == len(basis) and rank(vectors) == len(fields)
        assert len(basis) + len(fields) == len(inputs)
        entries += len(inputs)
        invariants += len(basis)
    print("cubic weights", 60, "tangent letters", entries)
    print("Jacobian coordinates", invariants, "bare fields", entries - invariants)
    print("zero directional derivatives", constraints)
