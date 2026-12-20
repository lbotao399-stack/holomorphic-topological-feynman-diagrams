"""Independent rank counts, Hensel lifts and the two-sided polynomial recurrence."""

from collections import defaultdict
from itertools import product
from math import comb

from flint import nmod_poly


def product_table(k, cap):
    """Fill the two towers of rectangular occupations."""
    table = {(0, 0): 1}
    for j in range(cap):
        for a, b in [(j, j + 1), (j + 1, j)]:
            out = defaultdict(int)
            for (r, n), value in table.items():
                for copies in range(k + 1):
                    i, l = r + copies * a, n + copies * b
                    if max(i, l) > cap:
                        break
                    out[i, l] += comb(k, copies) * value
            table = out
    return table


def theta_table(k, cap):
    """Lattice theta series times k ordinary partition series."""
    table = {(0, 0): 1}
    for _ in range(k):
        out = defaultdict(int)
        for ell in range(-cap - 1, cap + 2):
            r = ell * (ell - 1) // 2
            for (i, j), value in table.items():
                if max(i + r, j + r + ell) <= cap:
                    out[i + r, j + r + ell] += value
        table = out
        for j in range(1, cap + 1):
            for r, n in product(range(j, cap + 1), repeat=2):
                table[r, n] += table.get((r - j, n - j), 0)
    return table


def rank_tests(cap=32):
    checks = 0
    for k in range(1, 9):
        table, theta = product_table(k, cap + k), theta_table(k, cap)
        for r, n in product(range(cap + 1), repeat=2):
            value = table.get((r, n), 0)
            assert value == theta.get((r, n), 0)
            d = n - r
            L, f = divmod(d, k)
            minimum = min(
                r + d * j + k * j * (j - 1) // 2 for j in range(-cap - 1, cap + 2)
            )
            assert minimum == r - k * L * (L - 1) // 2 - f * L
            assert (value > 0) == (minimum >= 0)
            if minimum == 0:
                assert value == comb(k, f)
            if minimum >= 0:
                assert value == table[minimum, minimum + f]
            checks += 1
        print("k", k, "ABJM ranks 0..10", *(table[i, i] for i in range(11)))
    print("Occupation / theta / Page checks", checks)


# Series in epsilon over a prime field. Coefficients of the holonomy
# polynomials below are themselves such series.
PRIME = 1000003
PREC = 6
ONE = nmod_poly([1], PRIME)
EPS = ONE.left_shift(1)
P = 17  # The p in the calculation. The product ab is one.
Q = P * (ONE + EPS)


def power(a, n):
    return pow(int(a), n, PRIME)


def inv(a):
    return a.inverse_series_trunc(PREC + 1)


def lift(k, choices):
    """Hensel lift simultaneous strings (source index, k-th root of unity)."""
    xi = [power(5, k), power(7, k)]
    paths = []
    for s, phase in choices:
        centre = phase * power(5, -s) * power(7, 1 - s) % PRIME
        assert power(phase, k) == 1
        length = abs(2 * s - 1)
        start = int(s <= 0)
        left = centre * power(P, -(length // 2)) % PRIME
        root = left
        w = []
        prefix = 1
        for i in range(length):
            node = (start + i) % 2
            sign = 1 - 2 * node
            prefix = prefix * xi[node] * power(root, sign * k) % PRIME
            if i + 1 == length:
                assert prefix == 1
            else:
                w.append(ONE * power(1 - power(prefix, -sign), -1))
            root = root * P % PRIME
        paths.append([start, left * ONE, w])

    def evaluate():
        roots, components = [[], []], []
        for start, left, w in paths:
            path, root = [], left
            for i in range(len(w) + 1):
                node = (start + i) % 2
                path.append((node, len(roots[node])))
                roots[node].append(root)
                if i < len(w):
                    root = (root * P * (ONE + EPS * w[i])).truncate(PREC + 1)
            components.append(path)
        equations = [
            [(xi[0] * z**k).truncate(PREC) for z in roots[0]],
            [(xi[1] * inv(z**k)).truncate(PREC) for z in roots[1]],
        ]
        for i, u in enumerate(roots[0]):
            for j, v in enumerate(roots[1]):
                D = (v - P * u) * (v - power(P, -1) * u)
                N = (v - Q * u) * (v - inv(Q) * u)
                assert bool(D[0]) == bool(N[0])
                if not D[0]:
                    D, N = D.right_shift(1), N.right_shift(1)
                equations[0][i] = (equations[0][i] * N * inv(D)).truncate(PREC)
                equations[1][j] = (equations[1][j] * D * inv(N)).truncate(PREC)
        return roots, components, equations

    for order in range(1, PREC):
        roots, components, equations = evaluate()
        for path, data in zip(components, paths):
            start, left, w = data
            errors = []
            for node, index in path:
                error = equations[node][index] - ONE
                assert not error.truncate(order)
                errors.append(int(error[order]))
            orientation = 1 - 2 * start
            delta = -sum(errors) * power(orientation * k, -1) % PRIME
            data[1] += EPS**order * (delta * int(left[0]) % PRIME)
            for i, edge in enumerate(w):
                residual = sum(errors[: i + 1]) + (1 - i % 2) * orientation * k * delta
                value = int(edge[0])
                change = -residual * orientation * (-1) ** i * value * (value - 1)
                w[i] += EPS**order * (change % PRIME)
    roots, _, equations = evaluate()
    assert all(u == ONE for row in equations for u in row)
    for row in roots:
        assert len({int(u[0]) for u in row}) == len(row)
    return roots, xi


def polynomial(roots):
    coeff = [ONE]
    for z in roots:
        coeff = [a - (b * z).truncate(PREC) for a, b in zip([0] + coeff, coeff + [0])]
    return coeff


def shifted(coeff, ratio):
    plus = ONE
    out = [0 * ONE] * (2 * len(coeff) - 1)
    for i, value in enumerate(coeff):
        left = (value * plus).truncate(PREC)
        shift = ONE
        for j, other in enumerate(coeff):
            out[i + j] = out[i + j] + (left * other * shift).truncate(PREC)
            shift = (shift * inv(ratio)).truncate(PREC)
        plus = (plus * ratio).truncate(PREC)
    return out


def exchange(current, previous, m, k, xi):
    coefficient = power(xi[0], m) * power(xi[1], m - 1) % PRIME
    a, b = shifted(current, P * ONE), shifted(current, Q)
    zero = 0 * ONE
    rem = [u - coefficient * v for u, v in zip(a + [zero] * k, [zero] * k + b)]
    out = []
    while len(rem) >= len(previous):
        c = (rem[-1] * inv(previous[-1])).truncate(PREC)
        out.append(c)
        for i, value in enumerate(reversed(previous)):
            rem[-1 - i] = rem[-1 - i] - (c * value).truncate(PREC)
        assert not rem.pop()
    assert not any(rem) and out[-1][0] and out[0][0]
    return out[::-1]


def polynomial_tests():
    for k, choices in [
        (1, [(s, 1) for s in [0, 1, 2, -2, 4]]),
        (2, [(s, u) for s in [-1, 1, 3] for u in [1, -1]]),
        (1, [(6, 1), (-2, 1), (-1, 1)]),
    ]:
        roots, xi = lift(k, choices)
        r, n = map(len, roots)
        rows = {i: polynomial(row) for i, row in enumerate(roots)}
        for direction in (1, -1):
            for step in range(6):
                m = int(direction == 1) + step * direction
                j = m + direction
                rows[j] = exchange(rows[m], rows[m - direction], m, k, xi)
                assert len(rows[j]) - 1 == r + j * (n - r) + k * j * (j - 1) // 2
        print(
            "Levels",
            (k, -k),
            "ranks",
            (r, n),
            "degrees -6..7",
            *(len(rows[m]) - 1 for m in sorted(rows)),
        )
    print("Original equations and 36 exchanges mod", PRIME, "through order", PREC - 1)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    rank_tests()
    polynomial_tests()
