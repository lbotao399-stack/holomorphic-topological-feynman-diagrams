"""Exact finite checks for the open-colour symbol argument. No project imports."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import factorial


def add(row, column, coeff):
    if coeff:
        row[column] = row.get(column, 0) + coeff
        if not row[column]:
            del row[column]


def scaled(row, other, coeff):
    if coeff:
        for k, c in other.items():
            add(row, k, c * coeff)


def reduce_row(pivots, row):
    while row:
        k = min(row)
        if k not in pivots:
            pivots[k] = {j: F(v, row[k]) for j, v in row.items()}
            break
        scaled(row, pivots[k], -row[k])


def cross(i, j):
    if i == j:
        return -1, 0
    return 3 - i - j, 1 if (j - i) % 3 == 1 else -1


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def tensor(a, b, p, q, x, y, degree):
    """Unknown Taylor coefficients, ordinary powers, S symmetric, U unrestricted."""
    out = {}
    for i in range(degree + 1):
        j = degree - i
        if a == b and p == q:
            add(out, ("S", min(i, j), max(i, j)), x**i * y**j)
        if a == p and b == q:
            add(out, ("U", i, j), x**i * y**j)
        if b == p and a == q:
            add(out, ("U", i, j), y**i * x**j)
    return out


def eq(a, b, vectors, colours, degree):
    # Normalized separation along axis one. Evaluate (3.41) on b(0)c(w).
    out = {}
    for k in range(3):
        p, q, r = vectors[k:] + vectors[:k]
        i, j, h = colours[k:] + colours[:k]
        x, y, z = p[0], q[0], r[0]
        bracket, sign = cross(i, j)
        wedge = det(p, r) + det(q, r)
        if sign:
            scaled(out, tensor(a, b, bracket, h, x + y, z, degree), wedge * sign)
        # (ad_P T)_A=f_{A P D} T_D, with numerical colour metric delta.
        slot, sign = cross(a, i)
        if sign:
            scaled(out, tensor(slot, b, j, h, y, z, degree), -det(q, r) * sign)
        slot, sign = cross(b, i)
        if sign:
            for d in range(degree + 1):
                scaled(
                    out,
                    tensor(a, slot, j, h, y, z, degree - d),
                    -det(q, r) * sign * F(x**d, factorial(d)),
                )
    return out


def sol(key):
    # Adjacent triangle with c at w, and epsilon contraction of translation
    # with the odd vector field from (3.14).
    name, i, j = key
    if name == "S":
        return F(2, factorial(i + 1) * factorial(j + 1)), 0
    return -F(2, factorial(i) * factorial(j + 1) * (i + j + 2)), F(
        int(i == 0), factorial(j)
    )


directions = [
    ((1, 0), (0, 1), (-1, 2)),
    ((0, 1), (2, 0), (3, 1)),
    ((2, -1), (1, 2), (0, 1)),
    ((1, 0), (2, 3), (3, 1)),
    ((3, 2), (2, -1), (4, 1)),
    ((-2, 1), (1, 3), (5, -2)),
    ((2, 0), (1, 1), (6, 3)),
    ((3, 1), (4, -2), (5, 1)),
]
# Cyclic and colour covariance allow a small basis for the finite controls.
cases = [
    (1, 2, 0, 0, 0),
    (2, 0, 0, 1, 0),
    (0, 2, 0, 1, 0),
    (0, 0, 0, 1, 2),
    (0, 1, 2, 2, 2),
]
pivots = {}
unknowns = 0
for degree in range(9):
    unknowns += degree + 1 + degree // 2 + 1
    for momenta, (a, b, i, j, k) in product(directions, cases):
        row = eq(a, b, momenta, (i, j, k), degree)
        for index in range(2):
            total = sum(c * sol(key)[index] for key, c in row.items())
            assert total == 0, (momenta, a, b, i, j, k, degree, index, total)
        reduce_row(pivots, row)
    for momenta in directions:
        row = eq(1, 2, momenta, (0, 0, 0), degree + 1)
        assert all(i + j <= degree for _, i, j in row)
        for index in range(2):
            assert sum(c * sol(key)[index] for key, c in row.items()) == 0
        reduce_row(pivots, row)
    print(
        f"bc symbol through degree {degree}: {unknowns} unknowns, rank {len(pivots)}, nullity {unknowns - len(pivots)}"
    )
    assert unknowns - len(pivots) == 2

# At n >= 2, [P,T(P,P)]_i=0 for every slot, with T(P,P) quadratic.
# Compare all cubic colour monomials after taking the cross product with P.
for n in (2, 3):
    cols = list(product(range(3), repeat=n + 1))
    quadratics = list(combinations_with_replacement(range(3), 2))
    pivots = {}
    for slot in range(n + 1):
        rows = defaultdict(dict)
        for word, mon in product(cols, quadratics):
            for j in range(3):
                dest, sign = cross(j, word[slot])
                if not sign:
                    continue
                out = word[:slot] + (dest,) + word[slot + 1 :]
                add(rows[out, tuple(sorted((*mon, j)))], (word, mon), sign)
        for row in rows.values():
            reduce_row(pivots, row)
    count = len(cols) * len(quadratics)
    assert len(pivots) == count
    print(f"order {n} equal-colour tensor: rank {len(pivots)}/{count}")
    # y.(d_x-d_y)-n acts triangularly on x^I y^J.
    monomials = [
        m for d in range(6) for m in combinations_with_replacement(range(2 * n), d)
    ]
    pivots = {}
    for indices in monomials:
        row = {indices: -n - sum(j >= n for j in indices)}
        for i, j in enumerate(indices):
            if j < n:
                add(row, tuple(sorted(indices[:i] + (j + n,) + indices[i + 1 :])), 1)
        reduce_row(pivots, row)
    assert len(pivots) == len(monomials)
    print(
        f"order {n} shifted Euler operator through degree 5: rank {len(pivots)}/{len(monomials)}"
    )
