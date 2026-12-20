"""Exact signed corner tests for corner.md. Run with Python 3.10+ and mpmath."""

from fractions import Fraction as Q
from itertools import product
from math import prod

from b03_lib import (
    admissible,
    assign_bits,
    chi,
    formula_direction,
    reorder_sign,
    signed_incidence,
    wedge,
)


def factor(edges, t, fixed, minus=(), height=0):
    """Suppress dX, return U and the rational numerator of the full-line form."""
    nv = 1 + max(max(edge) for edge in edges)
    spec = {
        "kind": "real",
        "fixed": {v: Q(height if v == 0 else 0) for v in fixed},
        "source": {},
    }
    B = signed_incidence(
        nv, edges, [-1 if i in minus else 1 for i in range(len(edges))]
    )
    if not height:
        for row in B:
            for v in fixed:
                row[v] = 0
    bits = assign_bits(nv, len(t), [spec])[0]
    raw = formula_direction(nv, B, t, spec, bits)
    assert raw and all(not value.im for value in raw["form"].values())
    return raw["U"], {
        mask: value.re * raw["eps"]
        for mask, value in raw["form"].items()
        if mask < (1 << len(t)) and value
    }


def wedged(left, right):
    return {mask: x for mask, x in wedge(left, right).items() if x}


def coefficient(form, indices):
    return form.get(sum(1 << i for i in indices), Q(0))


def check_contraction():
    checks = 0
    for s, t, sigma, tau in product(range(1, 5), range(1, 8), (1, -1), (1, -1)):
        x, z = Q(5, 3), Q(7, 4)
        mean = (sigma * t * x + s * tau * z) / (s + t)
        u, v, retained = x - sigma * mean, mean - tau * z, x - sigma * tau * z
        # dy to the left in the ordered product, then dx,dz,ds,dt.
        lhs = [-1, sigma * tau, u / s, sigma * v / t]
        assert lhs == [-1, sigma * tau, retained / (s + t), retained / (s + t)]
        assert u**2 / s + v**2 / t == retained**2 / (s + t)
        checks += 1
    print("Bivalent full-line heat pushforward, both signs:", checks)


def one_root():
    # Enumerate representatives modulo free-coordinate reflections on a spanning tree.
    thetas = [
        ([(0, 1), (0, 2), (0, 3), (1, 4), (1, 5), (2, 4), (3, 5)], (0, 2)),
        ([(0, 1), (0, 2), (0, 3), (1, 4), (2, 4), (3, 5), (4, 5)], (0, 1, 3)),
    ]
    count, first, nonzero, pair_nonzero = 0, 0, 0, 0
    for edges, roots in thetas:
        t = [Q(i + 2, i + 1) for i in range(len(edges))]
        for root in roots:
            renamed = [(root if v == 0 else 0 if v == root else v) for v in range(6)]
            graph = [(renamed[x], renamed[y]) for x, y in edges]
            assert admissible(6, graph, 0, (), "bdry")
            slopes = []
            for height in (0, Q(1, 2), 3):
                rows = []
                chord = 5 if (1, 5) in edges else 4
                for minus in ((), (chord,), (6,), (chord, 6)):
                    _, form = factor(graph, t, (0,), minus, height)
                    rows.append(form)
                    nonzero += bool(form)
                slopes.append(rows)
            tangent = slopes[0][0]
            for f in slopes[0]:
                assert not wedged(f, tangent)
                first += 1
            for i, j in ((0, 0), (1, 0), (0, 2), (1, 2)):
                for f, g in product(slopes[i], slopes[j]):
                    pair = wedged(f, tangent)
                    pair_nonzero += bool(pair)
                    assert not wedged(pair, g)
                    count += 1
    assert nonzero and count == 320
    print("Root on corner, two-direction zeros:", first)
    print("On and off corner, signed three-direction zeros:", count)
    print("Nonzero individual factors and intermediate pairs:", nonzero, pair_nonzero)


GRAPH = [
    (0, 5),
    (5, 1),
    (5, 7),
    (6, 8),
    (8, 7),
    (6, 9),
    (9, 7),
    (1, 6),
    (2, 8),
    (3, 9),
    (4, 5),
]


def surviving(fixed):
    """Fixed-end restrictions and the integration parity at free vertices."""
    for eta in product((1, -1), repeat=11):
        if not all(
            (u not in fixed or eta[i] == -1) and (v not in fixed or eta[i] == 1)
            for i, (u, v) in enumerate(GRAPH)
        ):
            continue
        if all(chi(10, GRAPH, eta, v) == -1 for v in range(10) if v not in fixed):
            yield "".join("+" if x == 1 else "-" for x in eta)


def signs():
    assert admissible(10, GRAPH, 0, (1, 2, 3, 4), "bdry")
    dirs = [{"fixed": {0}}, {"fixed": {0}}, {"fixed": set(range(5))}]
    assert reorder_sign(11, dirs, 10) == -1
    left, right = list(surviving([0])), list(surviving(range(5)))
    assert len(left) == 4 and len(right) == 2
    rows = [
        (x, y, (1 if x[4] == "+" else -1) if x[4] != x[6] and y[4] == "+" else 0)
        for x, y in product(left, right)
    ]
    assert sum(value != 0 for _, _, value in rows) == 2
    print("All proper edge sets pass mixed admission:", 2**11 - 2)
    print("Projection survivors, out of 2^22 pairs:", len(rows))
    for x, y, sign in rows:
        print(x, y, "integrated sign from the two split identities", sign)
    # Free vertex switches in direction 0, also the five grounded edges in direction 2.
    for ground, chords in (([0], (4, 6)), (list(range(5)), (4,))):
        fixed_edges = (
            [i for i, (u, v) in enumerate(GRAPH) if u in ground or v in ground]
            if len(ground) > 1
            else []
        )
        free = [v for v in range(10) if v not in ground]
        generators = [sum(1 << i for i, e in enumerate(GRAPH) if v in e) for v in free]
        generators.extend(1 << i for i in fixed_edges)
        weights = list(surviving(ground))
        orbit = {0}
        for step in generators:
            for w in weights:
                chars = prod(
                    -1 if w[i] == "-" else 1 for i in range(11) if step >> i & 1
                )
                if step.bit_count() == 1 and fixed_edges:
                    e = step.bit_length() - 1
                    sign = -1 if GRAPH[e][0] in ground else 1
                else:
                    v = free[generators.index(step)]
                    sign = (-1) ** (1 + sum(u == v for u, _ in GRAPH))
                assert chars == sign
            orbit.update([key ^ step for key in orbit])
        assert len(orbit) == 1 << (11 - len(chords))
        cosets = {k for k in orbit}
        for i in chords:
            cosets.update([k ^ (1 << i) for k in cosets])
        assert len(cosets) == 2048
        print(
            "Orbit size, multiplicity after unfolding:",
            len(orbit),
            len(orbit) // 2 ** len(free),
        )


def determinant_normal(t, minus, x):
    """Literal 11-row coefficient in the normal direction, no Wick reduction."""
    B = signed_incidence(10, GRAPH, [-1 if i in minus else 1 for i in range(11)])
    columns = [(1, 7), (3, 4), (5, 6), (8, None), (9, None), (10, None)]
    rows = []
    for i, row in enumerate(B):
        y = sum(u * v for u, v in zip(x, row[5:]))
        rows.append(
            row[5:]
            + [(int(i == end) - int(i == start)) * y / t[i] for start, end in columns]
        )
    value = Q(1)
    for i in range(11):
        pivot = next((j for j in range(i, 11) if rows[j][i]), None)
        if pivot is None:
            value = Q(0)
            break
        if i != pivot:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            value = -value
        value *= rows[i][i]
        for j in range(i + 1, 11):
            scale = Q(rows[j][i]) / rows[i][i]
            rows[j] = [z - scale * w for z, w in zip(rows[j], rows[i])]
    u, v, w, l, h = x
    s = -1 if 4 in minus else 1
    r = -1 if 6 in minus else 1
    assert value == u**2 * l * h / (t[1] * t[8] * t[9] * t[10]) * (
        (v - l) / t[3] - (l - s * w) / t[4]
    ) * ((v - h) / t[5] - (h - r * w) / t[6])


def densities(t):
    a, b, c, d, e = t[0], t[1] + t[7], t[2], t[3] + t[4], t[5] + t[6]
    u, f = factor(GRAPH, t, [0])
    assert u == (b + c) * (d + e) + d * e
    assert not wedged(f, f)
    assert not wedged(factor(GRAPH, t, [0], (4, 6))[1], f)
    for i in (4, 6):
        v, g = factor(GRAPH, t, [0], (i,))
        z = b + c + (e if i == 4 else d)
        assert v == u + 4 * a * z + 4 * b * c
        w = wedged(g, f)
        value = coefficient(w, [1, 2, 3, 5])
        assert value * u * v == (-1 if i == 4 else 1) * 2 * a * z
        for minus in ((), (4,)):
            r, h = factor(GRAPH, t, range(5), minus)
            # Restrict the 6-form to the three splits and three leaf times.
            vertical = sum(
                (-1) ** (j + k + l)
                * coefficient(h, [(1, 7)[j], (3, 4)[k], (5, 6)[l], 8, 9, 10])
                for j, k, l in product(range(2), repeat=3)
            )
            top = wedged(w, h)
            assert coefficient(top, range(1, 11)) == value * vertical
            assert all(
                coefficient(top, [i for i in range(11) if i != k])
                == (-1) ** k * t[k] * value * vertical / a
                for k in range(11)
            )
            if all(s == 1 for s in t):
                assert (u, v, r) == (16, 44, 175 if minus else 159)
                assert vertical == (Q(269, 25000) if minus else Q(12801, 1191016))
                print(
                    "t=1, axis-0 minus",
                    i,
                    "axis-2 minus",
                    minus,
                    "U0 U1 U2",
                    v,
                    u,
                    r,
                    "ordered rational coefficient",
                    -value * vertical,
                )
    for minus in ((), (4,), (6,), (4, 6)):
        for point in [(1, 5, 3, -7, 8), (-4, 6, -3, 9, 11), (3, -2, -3, 0, 1)]:
            determinant_normal(t, minus, [Q(x) for x in point])


if __name__ == "__main__":
    check_contraction()
    one_root()
    signs()
    for times in [
        [1] * 11,
        list(range(1, 12)),
        list(range(11, 0, -1)),
        [10, 10000, 1, 100, 10, 10000, 10000, 1, 1, 10000, 100],
        [Q(i + 2, i + 1) for i in range(11)],
    ]:
        densities(list(map(Q, times)))
    print(
        "Tangent pair and horizontal top form at 5 time choices, 60 normal determinants: PASS"
    )
