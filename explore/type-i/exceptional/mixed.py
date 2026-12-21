"""Exceptional wall tests on noncommuting rotations and the null kinetic line."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
from random import Random

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "gravity"))
from sew import adjoint
from waves import LABELS, P, calculate


def clifford(x):
    # Twice the 4-dimensional spin action, stored as an even Clifford word.
    return tuple(
        ((1 << i) | (1 << j), int(x[i, j]))
        for i, j in combinations(range(5), 2)
        if x[i, j]
    )


@cache
def sign(a, b):
    return (-1) ** sum((b & ((1 << i) - 1)).bit_count() for i in range(5) if a >> i & 1)


def spin(actions, word):
    coeff = {0: 1}
    for i in word:
        step = {}
        for a, x in coeff.items():
            for b, y in actions[i]:
                step[a ^ b] = step.get(a ^ b, 0) + x * y * sign(a, b)
        coeff = step
    return F(4 * coeff.get(0, 0), 2 ** len(word))


def check(seed):
    gen = Random(seed)

    def skew():
        x = np.array([[gen.randint(-1, 1) for _ in range(5)] for _ in range(5)])
        return x - x.T

    x = [[skew() for _ in LABELS] for _ in range(2)]
    v = np.array(
        [[0 if i == j else gen.randint(-1, 1) for i in range(5)] for j in LABELS]
    )
    v[-1] = gen.sample([1, 1, 0, -1, -1], 5)
    r = [a[:, None] * p[None, :] for a, p in zip(v, P)]
    rot = [[adjoint(t) for t in row] for row in x]
    gamma = [[clifford(t) for t in row] for row in x]
    for i in range(2):
        assert np.any(x[i][-2] @ x[i][-1] != x[i][-1] @ x[i][-2])
        for m in x[i] + rot[i] + r:
            assert int(abs(m).sum(axis=1).max()) <= 40
    assert 10 * 40**6 < 2**60

    @cache
    def trace(kind, word):
        ms = (x + rot + [r])[kind]
        m = ms[word[0]]
        for i in word[1:]:
            m = m @ ms[i]
        return int(m.trace())

    def gauge(word):
        if not word:
            return F(496)
        return sum(
            trace(i + 2, w) + 11 * trace(i, w) + 32 * spin(gamma[i], w)
            for i in range(2)
            for w in permutations(word)
        ) / factorial(len(word))

    for k in (0, 2, 4, 6):
        moment, closed = calculate(v, k) if k else (F(1), F(0))
        heat = moment * gauge(LABELS[k:]) / 2 + closed

        def pair(w, k=k):
            if min(w) >= k:
                return F(trace(0, w), 2), F(trace(1, w), 2), F(0)
            return F(0), F(0), F(trace(4, w) if max(w) < k else 0)

        def quartic(w, k=k, pair=pair):
            a, b, p = pair(w[:2])
            c, d, q = pair(w[2:])
            u = trace(4, w) if max(w) < k else 0
            return a * c - a * d + b * d - (a + b) * q / 2 + p * q / 8 + F(u, 4)

        sew = F(0)
        for ij in combinations(LABELS, 2):
            a, b, p = pair(ij)
            rest = tuple(i for i in LABELS if i not in ij)
            sew -= (a + b - p) * sum(quartic(w) for w in permutations(rest)) / 24
        assert heat + sew == 0
        print("seed", seed, "vectors", k, "wheel", heat, "exchange", sew)


def null_test():
    v = np.zeros((6, 5), dtype=np.int64)
    v[0, 1] = v[1, 0] = 1
    s, _ = calculate(v, 2)
    assert s == F(-1, 12)
    t = np.zeros((5, 5), dtype=np.int64)
    t[0, 1] = 1
    t[1, 0] = -1
    # Use (t, i t) in the two factors.
    a = F(int((t @ t).trace()), 2)
    q = a**2 - a * (-a) + (-a) ** 2
    rot = adjoint(t)
    c4 = 2 * (
        int(np.linalg.matrix_power(rot, 4).trace())
        + 11 * int(np.linalg.matrix_power(t, 4).trace())
        + 32 * spin([clifford(t)] * 4, range(4))
    )
    wheel = s * c4 / 2
    cubic = 2 * wheel / (6 * q)
    assert (q, c4, wheel, cubic) == (3, 72, -3, F(-1, 3))
    print("null kinetic pair", a, -a, "quartic", q, "wheel", wheel, "b2", cubic)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    null_test()
    for test in (121, 512, 708):
        check(test)
