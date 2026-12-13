"""Sixfold products of residual symbols by cyclicity at the middle kinetic symbol."""

from collections import Counter
from itertools import permutations, combinations, combinations_with_replacement, product
from math import factorial
import json
from zero import cliff, pair, metric, top, D, sign, opening, bilinear


def antisym(labels, state=0):
    if len(labels) != len(set(labels)):
        return Counter()
    out = Counter()
    for w in permutations(labels):
        v, c = cliff(tuple(metric(i) for i in w), state)
        out[v] += sign(w) * sign(labels) * c
    assert all(z % factorial(len(labels)) == 0 for z in out.values())
    return {v: z // factorial(len(labels)) for v, z in out.items() if z}


def flux(labels):
    out = Counter()
    for mu in D:
        for k, w in antisym(labels).items():
            v, c = cliff((mu,), k)
            out[mu, v] += c * w
        for i, t in enumerate(labels):
            if t == mu:
                for k, w in antisym(labels[:i] + labels[i + 1 :]).items():
                    out[mu, k] -= 3 * (-1) ** i * w
    return {i: x for i, x in out.items() if x}


def kinetic(p, psi):
    row = Counter()
    for mu in D:
        for (nu, k), z in psi.items():
            for j, v in antisym((mu, p, nu), k).items():
                row[mu, top - j] += z * v * pair(top - j)
    return {a: z for a, z in row.items() if z}


def dot(v, w):
    return sum(x * w.get(a, 0) for a, x in v.items())


def middle():
    M = opening()
    _, B, L = bilinear()
    counts = Counter()
    for perm in permutations(range(5)):
        i, *_ = perm
        j, k, l, m, n = (x + 5 for x in perm)
        for kind, labels, right in [
            ("beta", (j, k, l, m), {(10, 0): 1}),
            ("gamma", (i, k, l, m), {(j, 1 << i): 1}),
        ]:
            left = flux(labels)
            V = kinetic(n, left)
            for a in (B, L):
                assert all(not dot(row, x) for x in (left, right) for row in a.values())
            assert all(not dot(row, V) for row in M.values())
            z = dot(right, V) * sign(perm)
            assert z == (3 if kind == "beta" else -3)
            counts[kind, z] += 1
    return [[name, z, m] for (name, z), m in sorted(counts.items())]


# Finite SU(5) character check on normal-ordered commutator cohomology.
# The triple is doubled mass, charge, holomorphic tensor variance.
labels = {"beta": (-3, 15, 0), "gamma": (-2, 8, -1), "X": (-1, 7, 1), "nu": (0, 0, 0)}


def unit(w):
    if not w:
        return [(0,) * 5]
    return [tuple(w * (i == j) for i in range(5)) for j in range(5)]


def mult(a, b, k, s):
    # Dualize a and the holomorphic symbols of order s.
    weights = Counter()
    for v, w, f, g in product(
        unit(a), unit(b), combinations(range(5), k), combinations_with_replacement(range(5), s)
    ):
        weights[tuple(v[i] + w[i] + int(i in f) + g.count(i) for i in range(5))] += 1
    d, r = divmod(a + b + k + s, 5)
    if r:
        return 0
    return sum(
        sign(p) * weights[tuple(d + p[i] - i for i in range(5))] for p in permutations(range(5))
    )


def test_shapes():
    h = []
    pairings = []
    for (name, (m, q, v)), (target, (n, r, w)), k, t in product(
        labels.items(), labels.items(), range(6), range(2)
    ):
        for s in range(1, 6):
            if (m + 2 * s - 1, q - 2 * s - 5) == (n + k + t, r - 3 * k - 5 * t):
                copies = mult(-v, w, k, s)
                if copies:
                    h.append([s, name, target, k, t, copies])
        if (m + n + k + t, q + r - 3 * k - 5 * t) == (3, -5) and name <= target:
            copies = mult(v, w, k, 0)
            if copies:
                pairings.append([name, target, k, t, copies])
    assert [sum(n for j, *_, n in h if j == s) for s in range(1, 6)] == [4, 4, 0, 0, 0]
    assert sum(v[-1] for v in pairings) == 3
    return sorted(h), sorted(pairings)


def sqrt_test():
    # S=1+N, N^5=0. Check the exact self-adjoint correction
    # 128 S^(-1/2) as a polynomial.
    c = [128, -64, 48, -40, 35]
    assert all(
        sum(c[i] * c[j] for i, j in product(range(5), repeat=2) if i + j in (n, n - 1))
        == 128**2 * (n == 0)
        for n in range(5)
    )
    return c


if __name__ == "__main__":
    h, b = test_shapes()
    print(
        json.dumps(
            dict(kinetic=middle(), symbol_types=h, pairing_types=b, sqrt_times_128=sqrt_test()),
            indent=2,
        )
    )
