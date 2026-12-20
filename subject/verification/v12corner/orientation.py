"""Signed minors before the real Gaussian integrations, using no evaluator."""

from collections import Counter
from itertools import combinations, product

from flint import fmpq as Q
from flint import fmpq_mat as Matrix

from corners import CLASSES, EDGES, ETA, odd_order, rows

EDGE_GROUPS = ((0,), (1, 7), (2,), (3, 4), (5, 6))


def tangential(signs):
    b = rows(0, signs)
    edges = range(11)

    def minor(order):
        return int(Matrix([[b[e, j] for j in range(9)] for e in order]).det())

    gram = {}
    form = {}
    for i, j in combinations(edges, 2):
        rest = [e for e in edges if e not in (i, j)]
        c = minor(rest)
        if c:
            gram[i, j] = c * c
        if not i:
            continue
        coeff = []
        for k in edges:
            if k in (i, j):
                coeff.append(0)
                continue
            base = [e for e in rest if e != k]
            # Cauchy-Binet for b_i adj(Lambda) b_j^T. The complement is i,j,k.
            coeff.append(
                (-1) ** (19 + i + j) * c * minor(base + [i]) * minor(base + [j])
            )
        if any(coeff):
            form[i, j] = coeff

    # Prove the two-form is a polynomial in just the five path sums and their differentials.
    reduced = {}
    covered = set()
    for i, j in combinations(range(1, 5), 2):
        for x, y in product(EDGE_GROUPS[i], EDGE_GROUPS[j]):
            v = form.get(tuple(sorted((x, y))), [0] * 11)
            v = [a if x < y else -a for a in v]
            assert not any(v[8:])
            assert all(len({v[k] for k in group}) == 1 for group in EDGE_GROUPS)
            linear = tuple(v[g[0]] for g in EDGE_GROUPS)
            assert reduced.setdefault((i, j), linear) == linear
            covered.add(tuple(sorted((x, y))))
    assert set(form) <= covered
    aggregate = {}
    for i, j in combinations(range(5), 2):
        for x, y in product(EDGE_GROUPS[i], EDGE_GROUPS[j]):
            val = gram.pop(tuple(sorted((x, y))), 0)
            assert aggregate.setdefault((i, j), val) == val
    assert not gram
    expected = {(1, 3): 1, (1, 4): 1, (2, 3): 1, (2, 4): 1, (3, 4): 1}
    if signs == (1, -1):
        expected.update({(0, 1): 4, (0, 2): 4, (0, 3): 4, (1, 2): 4})
    if signs == (-1, 1):
        expected.update({(0, 1): 4, (0, 2): 4, (0, 4): 4, (1, 2): 4})
    if signs == (-1, -1):
        expected.update({(0, 3): 4, (0, 4): 4})
    assert {ij: z for ij, z in aggregate.items() if z} == expected
    return reduced


def wedge(form, ordinary):
    result = Counter()
    for (i, j), a in form.items():
        for (k, l), b in ordinary.items():
            word = (i, j, k, l)
            if len(set(word)) < 4:
                continue
            for s, t in product(range(5), repeat=2):
                result[tuple(sorted((s, t)))] += odd_order(word) * a[s] * b[t]
    return {key: v for key, v in result.items() if v}


def change():
    # Columns b,c,d,e,x=t1,y=t3,z=t5,t8,t9,t10. The first chart fixes t0.
    j = Matrix(10, 10)
    for row, col, multiplier in [
        (1, 5, 1),
        (2, 2, 1),
        (3, 6, 1),
        (4, 3, 1),
        (4, 6, -1),
        (5, 7, 1),
        (6, 4, 1),
        (6, 7, -1),
        (7, 1, 1),
        (7, 5, -1),
        (8, 8, 1),
        (9, 9, 1),
        (10, 10, 1),
    ]:
        j[row - 1, col - 1] = multiplier
    assert j.det() == 1
    return j


def normal(signs, positions, times):
    b = rows(2, signs)
    velocities = b * Matrix([[p] for p in positions])
    j = change()
    block = Matrix(11, 11)
    for i in range(11):
        for k in range(5):
            block[i, k] = b[i, k]
        if i:
            for k in range(6):
                block[i, 5 + k] = -velocities[i, 0] * j[i - 1, 4 + k] / times[i]
    p, q, r, s, h = positions
    d = Q(q - s, times[3]) - Q(s - signs[0] * r, times[4])
    e = Q(q - h, times[5]) - Q(h - signs[1] * r, times[6])
    expected = (
        Q(p, times[1]) * d * e * Q(s, times[8]) * Q(h, times[9]) * Q(p, times[10])
    )
    assert block.det() == expected != 0


def endpoint(eta):
    signs = [1] * 10
    for (i, j), val in zip(EDGES, eta):
        signs[i] *= -val
        signs[j] *= val
    return signs


def projected(axis):
    fixed = 5 if axis == 2 else 1
    good = {}
    projected_count = product_count = 0
    for eta in product((1, -1), repeat=11):
        polarities = endpoint(eta)
        if any(v > 0 for v in polarities[fixed:]):
            continue
        projected_count += 1
        if any(v < 0 for v in polarities[:fixed]):
            continue
        product_count += 1
        if any(
            (i < fixed and v != -1) or (j < fixed and v != 1)
            for (i, j), v in zip(EDGES, eta)
        ):
            continue
        key = (eta[4], eta[6])
        assert key not in good
        good[key] = "".join("+" if v == 1 else "-" for v in eta)
    assert product_count == 4 and len(good) == (4 if axis == 0 else 2)
    return good, projected_count, product_count


def margins():
    ordinary = [rows(axis, (1, 1)) for axis in [0, 2]]
    margin = Counter()
    for subset in range(1, 2**11 - 1):
        selected = [e for e in range(11) if subset >> e & 1]
        ranks = [
            Matrix([[b[e, j] for j in range(b.ncols())] for e in selected]).rank()
            for b in ordinary
        ]
        gap = 2 * ranks[0] + ranks[1] - 2 * len(selected)
        margin[gap] += 1
    assert min(margin) == 1 and sum(margin.values()) == 2046
    print("All-positive subset margins", sorted(margin.items()))


def gauge_orbits():
    orbits = set()
    for signs in CLASSES:
        sigma = [1] * 11
        sigma[4], sigma[6] = signs
        for changes in product((1, -1), repeat=9):
            rho = (1, *changes)
            edges = tuple(rho[i] * s * rho[j] for s, (i, j) in zip(sigma, EDGES))
            assert edges not in orbits
            orbits.add(edges)
    assert len(orbits) == 2048
    assert endpoint(ETA[0]) == [1] + [-1] * 9
    assert endpoint(ETA[2]) == [1] * 5 + [-1] * 5
    print("Distinct edge signatures per wall", len(orbits))


def main():
    margins()
    gauge_orbits()
    tang = [tangential(s) for s in CLASSES]
    raw = [wedge(x, tang[0]) for x in tang]
    assert raw == [
        {},
        {(0, 1): 8, (0, 2): 8, (0, 3): 8},
        {(0, 1): -8, (0, 2): -8, (0, 4): -8},
        {},
    ]
    print("Raw tangential numerators before two variances", raw)
    for sig in CLASSES:
        for positions in [(1, 5, 2, 3, 7), (-2, 1, 7, -5, 4), (2, -3, 4, 1, 3)]:
            normal(sig, positions, list(range(1, 12)))
    print("Normal block determinants 12, time orientation +1")
    wall0, n0, p0 = projected(0)
    wall2, n2, p2 = projected(2)
    assert (n0 * n2, p0 * p2, len(wall0) * len(wall2)) == (256, 16, 8)
    print(
        "Projected pairs",
        n0 * n2,
        "fixed vertex parity",
        p0 * p2,
        "fixed endpoints",
        len(wall0) * len(wall2),
    )
    surviving = {}
    for (i, j), a in wall0.items():
        for (k, l), b in wall2.items():
            coefficient = -(j - i) * (1 + k) * (1 + l)
            if coefficient:
                surviving[(a, b)] = coefficient
    assert surviving == {
        ("-++++--++++", "-+--+-+----"): 8,
        ("-++--++++++", "-+--+-+----"): -8,
    }
    print("Relative integrated weights", sorted(surviving.items()))


if __name__ == "__main__":
    main()
