"""Exact residual calculations for sharp-jet.md. Python standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import prod
import json


def spin_checks(limit):
    # Work from the characters in the two weights +1 and -1.
    def rep(r, odd, extra):
        weights = Counter({r - 2 * j: 1 for j in range(r + 1)})
        for _ in range(extra + int(odd == 1)):
            row = Counter()
            for k, c in weights.items():
                row[k - 1] += c
                row[k + 1] += c
            weights = row
        return {
            k: weights[k] - weights[k + 2]
            for k in weights
            if k >= 0 and weights[k] > weights[k + 2]
        }

    count = Counter()
    for W in range(4, limit + 1):
        for g in range(3):
            assert min(rep(W - g, g, 0)) >= W - 2
            assert min(rep(W - g - 1, g, 1)) >= W - 4
            count["minimum_weight_checks"] += 2
        assert rep(W - 2, 1, 1)[W - 4] == 1
        assert rep(W - 2, 0, 2)[W - 4] == 1
        assert min(rep(W - 1, 0, 1)) > W - 4
        count["last_blocks"] += 3
        # Degrees left on D and V_0 after all denominators.
        cases = [(W, 1), (W, 1) if W <= 5 else (W + 2, 1)]
        for d, v in cases:
            assert 2 * (W - 1) - d >= 2 and W - 1 - v >= 2
            count["extensions"] += 1
        for r in range(2, W + 1):
            for k in range(min(r, W // 2) + 1):
                b = -2 * (W - 1) - r + k
                if b > -2 * W + 1:
                    assert k >= 2 and r == k and W - 2 * k <= W - 4
                    if W - 2 * k == W - 4:
                        assert k == 2
                    count["exceptional_initial_counts"] += 1
    return dict(max_weight=limit, **count)


def mat(n, value):
    return tuple(tuple(value(i, j) for j in range(n)) for i in range(n))


def scale(c, A):
    return tuple(tuple(c * x for x in line) for line in A)


def add(A, B):
    return tuple(tuple(a + b for a, b in zip(x, y)) for x, y in zip(A, B))


def sub(A, B):
    return add(A, scale(-1, B))


def mul(A, B):
    BT = tuple(zip(*B))
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in BT) for row in A)


def trace(A):
    return sum(row[i] for i, row in enumerate(A))


def pairing(A, B):
    return trace(mul(A, B))


def wedge(a, b):
    return a[0] * b[1] - a[1] * b[0]


def combine(a, M):
    return sub(scale(a[0], M[1]), scale(a[1], M[0]))


def vdm(lam):
    return prod(a - b for a, b in combinations(lam, 2))


def charpoly(zz):
    coeff = [1]
    for z in zz:
        coeff = (
            [-z * coeff[0]]
            + [a - z * b for a, b in zip(coeff, coeff[1:])]
            + [coeff[-1]]
        )
    return coeff


def cross_homotopy(gap):
    # One letter in each position L=2j and R=j1, then the two common Y slots.
    # Left, right and spectator bits designate odd letters in their written order.
    def derivation(state, reverse):
        result = Counter()
        if reverse:
            if state & 1:
                result[state ^ 1] = F(1, gap)
        else:
            if not (state & 1):
                result[state ^ 1] = gap
            if not (state & 2):
                result[state ^ 2] = (-1) ** (state & 1) * (-gap)
        return result

    for w in range(16):
        result = Counter()
        for first in [False, True]:
            for i, a in derivation(w, first).items():
                for j, b in derivation(i, not first).items():
                    result[j] += a * b
        assert {k: v for k, v in result.items() if v} == {w: 1}
    return 16


def color_checks(n, traceless):
    stats = Counter()
    c = -sum(range(1, n - 1)) + (0 if traceless else 3)
    other = [c + n * i for i in range(1, n - 1)]
    eig = [c, c] + other
    assert not traceless or sum(eig) == 0
    D = prod(c - x for x in other)
    V = vdm(other)
    B = D * D * V
    ident = mat(n, lambda i, j: int(i == j))
    zero = scale(0, ident)
    I = mat(n, lambda i, j: int(i == j < 2))
    P = mat(n, lambda i, j: int(i == 0 and j == 1))
    A = add(P, mat(n, lambda i, j: int(i == j) * eig[i]))
    assert B and D

    def lin(z):
        return sub(A, scale(z, ident))

    def matrix_poly(roots):
        value = ident
        for root in roots:
            value = mul(value, lin(root))
        return value

    # Direct value and first derivative of the scaled idempotents, without
    # evaluating any rational entry at a zero denominator.
    velocities = [1, -1] + [0] * (n - 2)
    rows = []
    for k in range(n):
        f = ident
        df = zero
        idx = [j for j in range(n) if j != k]
        for i in idx:
            df = sub(mul(df, lin(eig[i])), scale(velocities[i], f))
            f = mul(f, lin(eig[i]))
        h = (-1) ** k
        dh = 0
        for i, j in combinations(idx, 2):
            dh = dh * (eig[i] - eig[j]) + h * (velocities[i] - velocities[j])
            h *= eig[i] - eig[j]
        assert scale(h, f) == (scale((-1) ** k * B, P) if k < 2 else zero)
        expected = I if k < 2 else mat(n, lambda i, j: 2 * int(i == j == k))
        assert add(scale(h, df), scale(dh, f)) == scale(B, expected)
        rows.append([h * v for v in charpoly([eig[i] for i in idx])])
        stats["scaled_matrix_jets"] += 1
    assert rows[0][-1] != 0 and rows[1] == [-x for x in rows[0]]
    assert all(not any(row) for row in rows[2:])

    R = matrix_poly(other)
    Rp = sum(prod(c - y for y in other if y != x) for x in other)
    assert mul(lin(c), R) == scale(D, P)
    assert sub(R, scale(Rp, P)) == scale(D, I)
    ordered = []
    for j, z in enumerate(other, 2):
        rest = [a for a in other if a != z]
        Dj = prod(z - y for y in rest)
        L = matrix_poly(rest)
        value = prod(c - y for y in rest)
        diff = sum(prod(c - y for y in rest if y != x) for x in rest)
        E = mat(n, lambda a, b: int(a == b == j))
        assert sub(sub(L, scale(value, I)), scale(diff, P)) == scale(Dj, E)
        ordered.append((j, z, Dj, E, L))
        stats["cross_homotopies"] += cross_homotopy(z - c)

    # Test the symmetric selector for every location of a double root.
    for i, j in combinations(range(n), 2):
        ordered_eig = iter(other)
        lam = [c if h in (i, j) else next(ordered_eig) for h in range(n)]
        for a, b in combinations(range(n), 2):
            rest = [v for t, v in enumerate(lam) if t not in (a, b)]
            mult = vdm(rest) ** 2 * prod((lam[a] - z) * (lam[b] - z) for z in rest)
            assert mult == (D**2 * V**2 if (i, j) == (a, b) else 0)
            stats["pair_selector"] += 1

    # For arbitrary U and v, compute the first variation U -> U + epsilon [v,A].
    # All checks below are linear in v, hence exact on symbolic odd coefficients.
    def test_field(seed):
        base = mat(
            n,
            lambda i, j: ((i + seed + 1) * (j * j + 3 * seed + 1) + i * j * seed) % 29
            - 14,
        )
        return sub(scale(n, base), scale(trace(base), ident)) if traceless else base

    for seed in range(1, 7):
        U = [test_field(seed), test_field(seed + 1)]
        v = [test_field(3 * seed + 4), test_field(5 * seed + 3)]
        dU = [sub(mul(a, A), mul(A, a)) for a in v]
        X = [pairing(P, x) for x in U]
        Y = [pairing(P, x) for x in v]
        assert all(not pairing(P, x) for x in dU)
        T = lambda x, y, J: pairing(P, sub(mul(mul(x, J), y), mul(mul(y, J), x)))
        t = T(*U, I)
        dt = T(dU[0], U[1], I) + T(U[0], dU[1], I)
        assert t == wedge(X, [x[0][0] - x[1][1] for x in U])
        assert dt == -2 * wedge(X, Y)
        assert T(*U, R) == D * t
        assert 2 * t * dt == -4 * t * wedge(X, Y)
        stats["block_variations"] += 1
        stats["nonzero_block"] += bool(t * dt)
        for J in [I] + [z[3] for z in ordered]:
            value = wedge(X, [pairing(J, m) for m in U])
            diff = wedge(X, [pairing(J, m) for m in dU])
            assert value * dt + diff * t == -2 * value * wedge(X, Y)
            stats["singlet_variations"] += 1
        Z = combine(X, U)
        dZ = combine(X, dU)
        vZ = combine(X, v)
        pair = lambda x, J, y: pairing(P, mul(mul(x, J), y))
        assert pair(Z, I, Z) == pair(Z, P, Z) == 0
        for j, z, Dj, E, L in ordered:
            assert dZ[1][j] == (z - c) * vZ[1][j]
            assert dZ[j][0] == (c - z) * vZ[j][0]
            assert pair(Z, L, Z) == Dj * pair(Z, E, Z)
            assert pair(Z, E, Z) == Z[1][j] * Z[j][0]
            # W=4, the smallest power available for the global extension.
            # Remove D^2 V_0^2 explicitly and check the cleared formula and Q_0 variation.
            factor = D**2 * V**2 * F(D, z - c) * F(V, Dj)
            assert factor.denominator == 1
            assert factor * D**3 * pair(Z, L, Z) == F(B**3, z - c) * pair(Z, E, Z)
            derivative = factor * D**3 * (pair(dZ, L, Z) + pair(Z, L, dZ))
            assert derivative == B**3 * (pair(vZ, E, Z) - pair(Z, E, vZ))
            stats["cleared_transition"] += 1
            stats["nonzero_transition"] += bool(derivative)
    return dict(**stats)


if __name__ == "__main__":
    totals = Counter()
    for n, flag in product(range(2, 10), (True, False)):
        totals.update(color_checks(n, flag))
    print(
        json.dumps(
            {
                "ranks": [2, 3, 4, 5, 6, 7, 8, 9],
                "matrix_types": ["traceless", "full"],
                "color": dict(totals),
                "spin": spin_checks(128),
            },
            sort_keys=True,
            indent=2,
        )
    )
