"""Six-source incoming-current calculation, independent of a characteristic-class formula."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import comb, factorial, prod
from random import Random

import numpy as np

LABELS = tuple(range(6))
P = np.vstack((np.eye(5, dtype=np.int64), -np.ones(5, dtype=np.int64)))
EYE = np.eye(5, dtype=np.int64)


def compositions(n, d):
    if d == 1:
        yield (n,)
        return
    for k in range(n + 1):
        for row in compositions(n - k, d - 1):
            yield (k, *row)


@cache
def lattice(k):
    """Total-order finite differences sum the integrated coefficients times (5+k)!."""
    nodes, weights = [], []
    for s in range(k + 1):
        for c in compositions(s, 6):
            nodes.append(c)
            weights.append((-1) ** (k - s) * comb(k + 5, k - s))
    assert len(nodes) == comb(k + 6, 6)
    return np.array(nodes, dtype=np.int64), np.array(weights, dtype=np.int64)


def exact_total(values, weights):
    # Convert to arbitrary-precision integers before summing the signed quadrature.
    return sum(int(v) * int(w) for v, w in zip(values, weights))


def calculate(v, k):
    """k vector fields first. Keep the other adjoint matrices in their circular order."""
    t, weights = lattice(k)
    assert v.shape == (6, 5) and (v * P).sum(axis=1).tolist() == [0] * 6
    assert abs(v).max() <= 2 and 1 <= k <= 6
    # Each current component is bounded by 6, so each closed matrix row
    # has absolute sum at most 120. The trace is bounded by 5*120**6.
    assert 5 * 120**6 < 2**60
    opened = Counter()
    closed = 0
    for rest in permutations(LABELS[1:]):
        order = (0, *rest)
        positions = list(order)
        sources = P[positions]
        partial = sources.cumsum(axis=0)
        outgoing = (
            partial[None, :, :] * t.sum(axis=1)[:, None, None]
            - (t @ partial)[:, None, :]
        )
        assert abs(outgoing).max() <= 6
        incoming = np.roll(outgoing, 1, axis=1)
        assert not np.any((t[:, :, None] * outgoing).sum(axis=1))
        assert not np.any(outgoing - incoming - t.sum(axis=1)[:, None, None] * sources)
        alpha = (v[positions][None, :, :] * incoming).sum(axis=2)
        assert np.array_equal(alpha, (v[positions][None, :, :] * outgoing).sum(axis=2))
        mask = np.asarray(order) < k
        scalar = np.prod(alpha[:, mask], axis=1)
        gauge = tuple(i for i in order if i >= k)
        if gauge:
            j = gauge.index(k)
            gauge = gauge[j:] + gauge[:j]
        opened[gauge] += exact_total(scalar, weights)
        if k == 6:
            matrix = EYE
            full = EYE
            for j, i in enumerate(order):
                first = alpha[:, j, None, None] * EYE
                second = v[i, :, None] * outgoing[:, j, None, :]
                # Divergence at each vertex, before any projection.
                matrix = (first - second) @ matrix
                full = (
                    first
                    - v[i, :, None]
                    * (outgoing[:, j, :] - incoming[:, j, :])[:, None, :]
                ) @ full
            actual = np.trace(matrix, axis1=1, axis2=2)
            ambient = np.trace(full, axis1=1, axis2=2)
            assert np.array_equal(actual, ambient - scalar)
            closed += exact_total(actual, weights)
    assert len(set(opened.values())) == 1
    return (F(sum(opened.values()), factorial(5 + k)), F(closed, factorial(5 + k)))


def cycle_moment(entries):
    """Read the trace polynomials on rank-one labelled Jacobians."""
    factor = {1: 0, 2: F(-1, 12), 3: 0, 4: F(1, 720), 5: 0, 6: F(-1, 30240)}
    opened = closed = F(0)
    k = len(entries)
    for perm in permutations(range(k)):
        weight = prod(int(entries[i, j]) for i, j in enumerate(perm))
        if not weight:
            continue
        cycles = []
        remaining = set(range(k))
        while remaining:
            i = min(remaining)
            length = 0
            while i in remaining:
                remaining.remove(i)
                length += 1
                i = perm[i]
            cycles.append(length)
        value = weight * prod(factor[m] for m in cycles)
        opened += value
        if k == 6:
            closed += 4 * value
            for j, m in enumerate(cycles):
                closed += F((-1) ** m * weight, factorial(m - 1)) * prod(
                    factor[n] for i, n in enumerate(cycles) if i != j
                )
    return opened, closed


def detector():
    row = np.zeros((6, 6), dtype=np.int64)
    for i in range(6):
        row[i, (i + 1) % 6] = 1
        row[i, (i + 2) % 6] = -1
    v = row[:, :5]
    assert np.array_equal(v @ P.T, row)
    assert not np.any(row * row.T)
    a, b = calculate(v, 6)
    assert (a, b) == cycle_moment(row) == (F(-1, 30240), F(31, 3780))
    assert -2 * b / a == 496
    print(
        "six-cycle test, open per generator",
        a / 2,
        "closed",
        b,
        "dimension",
        -2 * b / a,
    )
    print("SO(32)", 496 * a / 2 + b, "SO(31)", 465 * a / 2 + b, "E8", 248 * a / 2 + b)


def check():
    detector()
    rng = Random(561496)
    for trial in range(3):
        rows = []
        for i in range(6):
            while True:
                u = [rng.randrange(-2, 3) for _ in range(5)]
                if i < 5:
                    u[i] = 0
                if any(u) and (i < 5 or sum(u) == 0):
                    rows.append(u)
                    break
        v = np.array(rows, dtype=np.int64)
        for k in range(1 if trial == 0 else 2, 7, 1 if trial == 0 else 2):
            got = calculate(v, k)
            assert got == cycle_moment((v @ P.T)[:k, :k])
            print("trial", trial, "vectors", k, "open", got[0] / 2, "closed", got[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
