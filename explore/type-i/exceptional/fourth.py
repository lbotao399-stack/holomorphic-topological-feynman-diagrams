"""The exceptional colour comparison through length 13, before jet substitution."""

import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import comb, prod
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from characters import denominator, parts, trace


# Ordinary symmetric functions in the power-sum basis. Each tuple of cycle
# lengths denotes the corresponding monomial. Coefficients include 1/z_rho.
@cache
def split(p):
    m = Counter(p)
    return [
        (
            tuple(i for i, k in zip(m, c) for _ in range(k)),
            tuple(i for i, k in zip(m, c) for _ in range(m[i] - k)),
        )
        for c in product(*(range(u + 1) for u in m.values()))
    ]


def times(a, b, p):
    return sum(a(x) * b(y) for x, y in split(p))


@cache
def pbw(p):
    """Coefficient in Sym^k(free Lie), for all k, by PBW and Mobius inversion."""
    mu = {1: 1, 2: -1, 3: -1, 5: -1, 6: 1, 7: -1, 10: 1, 11: -1, 13: -1, 14: 1, 15: 1}
    t = Counter({0: F(1)})
    for r, k in Counter(p).items():
        b = {r // i: F(v, r) for i, v in mu.items() if r % i == 0}
        for i in range(k):
            b[0] = i
            out = Counter()
            for u, x in t.items():
                for v, y in b.items():
                    if y:
                        out[u + v] += x * y / (i + 1)
            t = out
    return t


@cache
def cyclic(q, p):
    t = Counter(pbw(p))
    if p and p[0] == 1:
        t.subtract(pbw(p[1:]))
    return sum(x for k, x in t.items() if k >= q)


@cache
def log_metric(p):
    return sum(
        F(cyclic(2, tuple(x // m for x in p)), m)
        for m in range(1, min(p) + 1)
        if all(x % m == 0 for x in p)
    )


@cache
def metric(p):
    if not p:
        return F(1)
    return F(sum(sum(x) * log_metric(x) * metric(y) for x, y in split(p) if x), sum(p))


def h(k):
    return lambda p: F(int(sum(p) == k), denominator(p))


def s66(p):
    return times(h(6), h(6), p) - times(h(7), h(5), p)


def s65(p):
    return times(h(6), h(5), p) - times(h(7), h(4), p)


def exterior2(p):
    return F(int(p == (1, 1)) - int(p == (2,)), 2)


def extra(p):
    if sum(p) == 12:
        return s66(p)
    if sum(p) == 13:
        return times(s65, exterior2, p) - times(s66, h(1), p)
    return 0


def colour():
    print("length, cycle types, E8 invariants, metric, octic, twelfth, two-row")
    for n in range(14):
        cases = 0
        for p in parts(n):
            a = metric(p)
            b = times(metric, lambda s: cyclic(8, s), p)
            c = cyclic(12, p)
            cols = [denominator(p) * z for z in (a, b, c, extra(p))]
            assert all(F(x).denominator == 1 for x in cols)
            assert trace(p) == sum(cols)
            if p == (1,) * n:
                row = (trace(p), *map(int, cols))
            cases += 1
        print(n, cases, *row)


# Root coordinates are doubled. Complex integer pairs avoid floating point.
def roots():
    out = []
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            row = [0] * 8
            row[i], row[j] = a, b
            out.append(row)
    out.extend(x for x in product((-1, 1), repeat=8) if prod(x) == 1)
    assert len(set(map(tuple, out))) == 240
    return np.array(out, dtype=np.int64)


def pair(x, y, outer=False):
    mul = np.outer if outer else np.multiply
    return mul(x[0], y[0]) - mul(x[1], y[1]), mul(x[0], y[1]) + mul(x[1], y[0])


def power(x, n):
    y = x
    for _ in range(n - 1):
        y = pair(y, x)
    return y


def skew(x, y):
    return tuple(m - m.T for m in pair(x, y, True))


def trace_coefficients():
    """Single traces after averaging the two half-spin characters."""
    # For q even, 2^q times the qth derivative of log cosh(t/2)
    # follows by differentiating cosh(t) = exp(log cosh(t)).
    cumulants = {}
    values = []
    for q in range(2, 15, 2):
        cumulants[q] = 1 - sum(comb(q - 1, j - 1) * v for j, v in cumulants.items())
        values.append(16 - 2 ** (q - 1) + F(64 * cumulants[q], 2**q))
    assert values == [30, 0, 0, -180, 0, -7560, 79200]
    print("single trace coefficients for degrees 2,4,...,14", *values)


def detectors():
    r = roots()
    q = r @ r.T // 4
    norm = q**2 + np.maximum(-q, 0) @ np.maximum(q, 0)
    for m, n in enumerate((64, 32, 12, 2, 4), -2):
        assert np.all(norm[q == m] == n)
    x = r[:, 0], r[:, 1]
    y = r[:, 2] + r[:, 4], r[:, 3] + r[:, 5]
    z = x[0] + y[0], x[1] + y[1]
    H = r[:, 6] + r[:, 7], np.zeros(len(r), dtype=np.int64)
    # Each doubled root pairing on these inputs has modulus at most 6.
    # The determinant of two pairings has modulus at most 72.
    assert 240**2 * 64 * 72**6 < 2**63
    assert 240 * 6**12 < 2**63
    p = tuple(F(int(a.sum()), 2**12) for a in power(z, 12))
    second = tuple(
        F(132 * int(a.sum()), 2**12) for a in pair(power(z, 10), power(H, 2))
    )
    print(
        "P12(z), second H derivative, as (real,imaginary)",
        tuple(map(int, p)),
        tuple(map(int, second)),
    )
    assert p == (-28350, 0) and second == (0, 997920)

    w = skew(x, y)
    v = skew(x, H)
    # The Casimir for B=Tr_ad/30 is half the root-length-two Casimir.
    value = tuple(
        F(30 * int((norm * a).sum()), 2**14) for a in pair(power(w, 4), power(v, 2))
    )
    assert value == (0, 432000)
    print("second H derivative of F in Y", tuple(map(int, value)))
    print("two length-13 coefficients", int(value[1]), 98 * int(value[1]), "times i")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    colour()
    trace_coefficients()
    detectors()
