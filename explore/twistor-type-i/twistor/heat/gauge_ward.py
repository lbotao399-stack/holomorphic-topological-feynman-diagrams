"""Free Ward symbols, scalar polarizations and graph constraints at degree zero."""

import json
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product, permutations
from math import factorial, comb

from flint import fmpz_mat


def two_form(i, j):
    if i == j:
        return 0, 0
    indices = list(combinations(range(9), 2))
    return indices.index(tuple(sorted((i, j)))), 1 if i < j else -1


def symbols():
    # Nine elementary forms, three for each marked input.
    # Undo the shift in the second slot before taking exterior products.
    relations = []
    for i, j in product(range(6), range(9)):
        row = [0] * 36
        for q, t in ((i, 1), (6 + i % 3, -1)):
            a, b = two_form(q, j)
            row[a] += t * b
        relations.append(row)
    rank = fmpz_mat(relations).rank()
    assert rank == 33
    # Descend explicitly to the last slot, for each derivative monomial.
    last = []
    for i, j in combinations(range(9), 2):
        a, b = two_form(6 + i % 3, 6 + j % 3)
        last.append(
            [int(a == two_form(s, t)[0]) * b for s, t in combinations(range(6, 9), 2)]
        )
    assert not any((fmpz_mat(relations) * fmpz_mat(last)).entries())
    assert fmpz_mat(last).rank() == 36 - rank
    # Two free holomorphic momenta and two derivatives.
    columns = list(
        product(combinations_with_replacement(range(6), 2), combinations(range(3), 2))
    )
    rows = []
    for k, (pair, form) in enumerate(columns):
        axes = sorted(i % 3 for i in pair)
        if axes != list(form):
            rows.append([int(i == k) for i in range(len(columns))])
    phases = fmpz_mat(rows).rank()
    for p in permutations(range(3)):
        for k, (pair, form) in enumerate(columns):
            out = tuple(sorted(3 * (i // 3) + p[i % 3] for i in pair))
            a, b = (p[i] for i in form)
            dest = columns.index((out, (min(a, b), max(a, b))))
            row = [0] * len(columns)
            row[k] += 1
            row[dest] -= 1 if a < b else -1
            rows.append(row)
    axes = fmpz_mat(rows).rank()
    # First two fields have exterior degree zero. The two signs from
    # the trace and their shifted exchange cancel each other.
    for k, (pair, form) in enumerate(columns):
        dest = columns.index((tuple(sorted((i + 3) % 6 for i in pair)), form))
        row = [0] * len(columns)
        row[k] += 1
        row[dest] -= 1
        rows.append(row)
    final = fmpz_mat(rows).rank()
    assert [phases, axes, final] == [51, 62, 63]
    return dict(
        holomorphic=len(columns) // 3,
        free=36 - rank,
        dimensions=[
            36 * 21,
            len(columns),
            len(columns) - phases,
            len(columns) - axes,
            len(columns) - final,
        ],
    )


def scalar_series(n):
    # Unlabelled weights G^(1/2); each ordered partition of labels
    # has its own multinomial coefficient.
    weights = [Fraction(comb(2 * i, i), 4**i) for i in range(n + 1)]
    pairs = 0
    rows = []
    for d in range(n + 1):
        two = four = Fraction()
        for i in range(d + 1):
            two += weights[i] * weights[d - i] * factorial(d)
            for j in range(d - i + 1):
                for k in range(d - i - j + 1):
                    l = d - i - j - k
                    four += (
                        weights[i] * weights[j] * weights[k] * weights[l] * factorial(d)
                    )
                    pairs += 1
        assert two == factorial(d)
        assert four == sum(
            comb(d, i) * factorial(i) * factorial(d - i) for i in range(d + 1)
        )
        # Common derivative on either entry cancels at every degree.
        assert sum((2 * i - d) * weights[i] * weights[d - i] for i in range(d + 1)) == 0
        rows.append([int(two), int(four)])
    return dict(distributions=pairs, derivative_orders=n, values=rows)


def inventory(limit):
    accepted = set()
    cases = 0
    # Number of spheres, gauge cubics, disks, local pairs,
    # and the number of open connected components.
    for s, g, d, r in product(range(limit + 1), repeat=4):
        if s + g + d + r > limit or not g + d + r or (3 * s + d) % 2:
            continue
        for b in range(1, g + d + r + 1):
            # All closed legs contracted. Every open component
            # needs a disk when there is a closed connection.
            ec = (3 * s + d) // 2
            eo = 2 * s + g + d - 2 * ec
            if ec and d < b:
                continue
            if 2 * eo > 3 * g + 2 * (d + r):
                continue
            i = eo - (g + d + r) + b
            j = ec - s - b + 1
            if min(i, j) < 0:
                continue
            cases += 1
            assert b - 2 + i + 2 * j + r == 0
            accepted.add((s, d, r, b, i, j))
    assert accepted == {(0, 0, 0, 1, 1, 0), (0, 2, 0, 2, 0, 0), (0, 0, 1, 1, 0, 0)}
    return dict(cases=cases, types=sorted(accepted))


def sign(q):
    return 1 - 2 * (q % 2)


def calc(p, x):
    m = len(p)
    y = [3 - pj - xj for pj, xj in zip(p, x)]
    # all adjoint signs, Y1 crossing other external coefficients
    v = 1 + m + (1 + y[0]) * sum(1 + pj for pj in p[1:])
    for a, b, c in zip(p, y, x):
        v += (1 + a) * (b + c) + (1 + b) * c
        # move exterior b behind c to match cross(a,c)g[z,b]
        v += b * c
    v += sum(x[:-1]) + sum((i + 1) * (j + 1) for i, j in zip(x, p[1:]))
    # Compute supertrace on unshifted space with total A=e_p theta_p

    # in ordered product move thetas all to left; cross odd P, and earlier wedge multipliers
    w = 3 - y[0]
    for j, a in enumerate(p):
        w += (1 + a) * (sum(p[: j + 1]) + j)
    return sign(v - w)


def paths():
    counts = []
    for m in range(1, 9):
        n = 0
        for p in product(range(4), repeat=m):
            if sum(p) != m - 1:
                continue
            for last in range(4):
                x = [last]
                for i in range(m - 1, 0, -1):
                    x.insert(0, x[0] + p[i] - 1)
                if min(x) < 0 or max(a + b for a, b in zip(p, x)) > 3:
                    continue
                assert calc(p, x) == sign(m)
                n += 1
        counts.append(n)
    return counts


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                paths=paths(),
                triangle=symbols(),
                weights=scalar_series(24),
                counts=inventory(24),
            ),
            indent=2,
        )
    )
