"""Independent exterior calculus and Gaussian moment checks. No project imports."""

from fractions import Fraction as F
from itertools import permutations, product
from math import comb
from collections import Counter
import json


def act(mask, j, wedge):
    if bool((mask >> j) & 1) == wedge:
        return 0, mask
    return (-1) ** ((mask % (1 << j)).bit_count()), mask ^ (1 << j)


def curvature():
    # Fix s=e_a. Compute 2 sum iota_i partial_i C on each output blade.
    for a, mask in product(range(3), range(8)):
        lhs = Counter()
        for i in range(3):
            for j, k in product(range(3), repeat=2):
                weight = (a == i and j == k) + (i == j and a == k)
                x, m = act(mask, k, False)
                y, m = act(m, j, True)
                z, m = act(m, i, False)
                lhs[m] -= weight * x * y * z
        x, m = act(mask, a, False)
        lhs[m] += 4 * x
        assert not any(lhs.values())
    return 24


def homotopy():
    # Variable is p-p0. K contracts the constant generators with this variable.
    def step(n, m, exterior):
        for i in range(3):
            c, b = act(m, i, exterior)
            if exterior:
                c *= n[i]
            if c:
                a = list(n)
                a[i] += -1 if exterior else 1
                yield tuple(a), b, c

    tests = 0
    for n in product(range(10), repeat=3):
        if sum(n) > 9:
            continue
        for m in range(8):
            expr = Counter()
            for d in (False, True):
                for r, s, x in step(n, m, d):
                    for u, v, y in step(r, s, not d):
                        expr[u, v] += x * y
            expr[n, m] -= sum(n) + m.bit_count()
            assert not any(expr.values())
            tests += 1
    return tests


def sign(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])


def exterior():
    # Three ordinary differences. The fourth heat volume closes the cycle.
    coefficients = Counter()
    for a in product(range(3), repeat=3):
        ordinary = [3 * j + i for j in range(3) for i in range(3) if i != a[j]]
        for b in product(range(3), repeat=3):
            order = ordinary + [3 * b[i] + i for i in range(3)]
            if len(set(order)) == 9:
                coefficients[a] -= (-1) ** sum(a) * sign(order)
    orientation = coefficients[0, 1, 2]
    assert abs(orientation) == 1
    assert coefficients == Counter(
        {p: orientation * sign(p) for p in permutations(range(3))}
    )
    return orientation


def det(a):
    return sum(
        sign(p) * a[0][p[0]] * a[1][p[1]] * a[2][p[2]] for p in permutations(range(3))
    )


def gaussian():
    checks = 0
    for u in product(range(1, 8), repeat=3):
        t = [F(k, 7) for k in u]
        psi = 1 + sum(t)
        q = [[1 + F(i == j) / t[i] for j in range(3)] for i in range(3)]
        inv = [
            [t[i] * (i == j) - t[i] * t[j] / psi for j in range(3)] for i in range(3)
        ]
        assert det(q) * t[0] * t[1] * t[2] == psi
        for i, j in product(range(3), repeat=2):
            assert sum(q[i][k] * inv[k][j] for k in range(3)) == (i == j)
        # Gaussian pairings by matching the Cartesian column labels.
        z = F()
        for p, r in product(permutations(range(3)), repeat=2):
            f = sign(p) * sign(r)
            for i in range(3):
                f *= 2 * inv[i][r.index(p[i])]
            z += f
        assert z * det(q) == 48
        checks += 1
    return checks


def integral():
    val = 8 * sum(F((-1) ** j * comb(3, j), 1 + j) for j in range(4))
    assert val == 2
    n = 96
    total = F()
    tail = F(1)
    for j in range(n):
        c = F(comb(j + 3, 3), 4 ** (j + 4))
        total += (
            48 * c * F(3 ** (j + 3) - 3 * 2 ** (j + 3) + 3, (j + 1) * (j + 2) * (j + 3))
        )
        tail -= c * 3**j
    assert 0 < val - total < 48 * tail < F(1, 10**6)
    return dict(
        orientation=exterior(),
        cube=str(val),
        terms=n,
        partial=str(total),
        tail=str(48 * tail),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                curvature=curvature(),
                homotopy=homotopy(),
                gaussian=gaussian(),
                marked=integral(),
            ),
            indent=2,
        )
    )
