"""Check the angular polynomials by direct chord evaluation and orbit specialization."""

import sys
from pathlib import Path

sys.path.insert(
    0,
    str(
        Path(__file__).resolve().parents[2]
        / "explore/five-d-cs-costello/order-six/cartan"
    ),
)
import lift64 as l
import mass64
import json
import numpy as np
from itertools import permutations
from itertools import product
from math import prod
from fractions import Fraction as Q
from struct import iter_unpack

# First full independent polynomial moment by 8-point open Newton-Cotes.
nodes = list(range(1, 9))


def quadrature(i):
    u = [1]
    for j in nodes:
        if i != j:
            u = [Q(x - j * y, i - j) for x, y in zip([0] + u, u + [0])]
    return sum(c * Q(9**k, k + 1) for k, c in enumerate(u))


weights = {i: quadrature(i) for i in nodes}
assert all(sum(weights[i] * i**k for i in nodes) == Q(9**k, k + 1) for k in range(8))
core = (4, 5, 8)


def linear(t, table):
    y0, y1, y2 = t
    m0, m1, m2, A, B, C, D, E, F, h01, h12, h02 = table
    vals = [
        ((i, j, s), k) for k, (i, j, s) in enumerate([(1, 0, 3), (1, 2, 7), (0, 2, 6)])
    ]
    P = {(0, 1): A, (0, 2): B, (1, 0): C, (1, 2): D, (2, 0): E, (2, 1): F}
    out = Q(0)
    coeff = prod(
        (y + (P[i, j] + P[j, i]) // y) ** 8
        for (i, j, s), y in zip([r[0] for r in vals], t)
    )
    for roots in product(nodes, repeat=3):
        lengths = {}

        def put(i, j, x):
            assert x > 0
            lengths[tuple(sorted((i, j)))] = x

        for i in range(3):
            put(i, core[i], table[i])
        for (i, j, s), k in vals:
            y = t[k]
            q = P[i, j] // y
            r = P[j, i] // y
            L = y + q + r
            x = y * roots[k] // 9
            for u, b in zip([i, j, core[j], core[i]], [x, y - x, r, q]):
                put(u, s, L * b)
            put(core[i], core[j], table[9 + k] - q * r)
        out += prod(weights[z] for z in roots) * l.moving_sign.cleared(
            l.T, [lengths[e] for e in l.edges]
        )
    return out / coeff


def orbit(e, c, u, powers):
    tests = []
    # Each column is an m-variable, one oriented P, or one unordered h.
    labels = (
        [(i,) for i in range(3)]
        + [(i, j) for i in range(3) for j in range(3) if i != j]
        + [(0, 1), (1, 2), (0, 2)]
    )
    assert len(c) * max(abs(int(c.min())), abs(int(c.max()))) < 2**63
    for p in permutations(range(3)):
        if u and p[0] != 0:
            continue
        ids = [tuple(p[k] for k in a) for a in labels]
        weights = [
            powers[labels.index(tuple(sorted(x)) if i >= 9 else x)]
            for i, x in enumerate(ids)
        ]
        index = e @ np.array(weights, dtype=np.int64)
        totals = np.zeros(int(index.max()) + 1, dtype=np.int64)
        np.add.at(totals, index, c)
        tests.append(sum(int(x) << j for j, x in enumerate(totals)))
    return tests


def check(path):
    files = mass64.chord_files(path)
    table = (11, 7, 2, 9, 9, 27, 18, 18, 36, 4, 9, 3)
    power = [[x**i for i in range(30)] for x in table]
    z = []
    for k in [0, 1]:
        z.append(
            Q(
                sum(
                    v[-1] * prod(power[j][i] for j, i in enumerate(v[:12]))
                    for v in iter_unpack("<12Bq", files[k].read_bytes())
                ),
                2520**3,
            )
        )
    totals = []
    for y in [9, 18]:
        u = linear((9, y, 9), table)
        assert u == z[0] + y * y * z[1]
        totals.append(str(u))
    powers = [1, 3, 8, 11, 2, 24, 16, 5, 19, 9, 27, 15]
    raw = []
    for k in [0, 1]:
        data = np.memmap(files[k], mode="r", dtype=[("e", "12u1"), ("c", "<i8")])
        raw.append(orbit(data["e"], data["c"], False, powers))
        del data
    extra = []
    for p in permutations(range(3)):
        keys = [(i, j) for i in range(3) for j in range(3) if i != j]
        extra.append(
            sum(1 << powers[3 + keys.index((p[i], p[j]))] for i, j in ((1, 2), (2, 1)))
        )
    expected = [
        sum(raw[0]) + 3 * sum(a * b for a, b in zip(extra, raw[1])),
        sum(raw[1][:2]),
    ]
    for k in [0, 1]:
        e, c = mass64.polynomial(files, k)
        assert sum(orbit(e, c, k, powers)) == expected[k]
        del e, c
    return dict(
        angular_point=table,
        coefficients=list(map(str, z)),
        averages=totals,
        orbit_powers=powers,
        orbit_sums=expected,
    )


if __name__ == "__main__":
    print(json.dumps(check(Path(sys.argv[1])), indent=1))
