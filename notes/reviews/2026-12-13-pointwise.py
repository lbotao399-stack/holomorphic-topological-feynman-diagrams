"""Small polarized trees over Q. Odd reversal, Pfaffian and three-form flow checks."""

from collections import Counter
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import prod
from random import Random

from flint import fmpq as Q, fmpq_mat as Mat

G = Q(-7, 3)
AXES = list(combinations(range(5), 3))


def neg(row):
    return tuple(-x for x in row)


def det(*rows):
    return Mat(list(map(list, rows))).det()


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def wedge(a, b, c):
    return [det(*([row[k] for k in j] for row in (a, b, c))) for j in AXES]


def coframe(p, rng, coincide):
    while True:
        c = tuple(tuple(rng.randint(-2, 2) for _ in range(5)) for _ in range(4))
        if coincide:
            # Both endpoint vectors equal (2,-3,1,0,0).
            c = tuple(
                r[:2] + (int(i == 0) - 2 * r[0] + 3 * r[1],) + r[3:] for i, r in enumerate(c)
            )
        if lam := G * det(p, *c):
            break
    w = Mat(list(map(list, c + (p,)))).inv().transpose().tolist()[:4]
    return c, w, lam


def tree(e):
    # The rightward internal edge carries the sum of all inputs on its left.
    n = e + 3
    p = [tuple((i + 1) ** j for j in range(5)) for i in range(n - 1)]
    p.append(neg(tuple(map(sum, zip(*p)))))
    momenta = []
    vertices = []
    count = e
    for i in range(e + 1):
        flags = []
        if i:
            flags.append((i - 1, -1))
        if i < e:
            momenta.append(neg(tuple(map(sum, zip(*p[: i + 2])))))
            flags.append((i, 1))
        while len(flags) < 3:
            flags.append((count, 1))
            count += 1
        vertices.append(flags[::-1] if i % 2 else flags)
    momenta += p
    for flags in vertices:
        assert all(not sum(s * momenta[a][k] for a, s in flags) for k in range(5))
    return momenta, vertices


def vertex(flags, momentum, chart):
    # Table index = X when >=4, otherwise potential. Entry number is modulo 4.
    p = [momentum[a] if s > 0 else neg(momentum[a]) for a, s in flags]
    table = {}
    for row in product(range(8), repeat=3):
        x = [i for i, j in enumerate(row) if j >= 4]
        test = [chart[a][int(row[i] >= 4)][row[i] % 4] for i, (a, _) in enumerate(flags)]
        if not x:
            t = G * det(test[0], p[1], test[1], p[2], test[2])
        elif len(x) == 2:
            i, j = x
            k = 3 - i - j
            t = dot(p[k], test[i]) * dot(test[k], test[j]) - dot(p[k], test[j]) * dot(
                test[k], test[i]
            )
        else:
            t = Q(0)
        table[row] = t
    return table


def monomial(a, lam):
    if not a:
        return (), Q(1)
    if a == 4:
        return (0, 1, 2), 1 / lam
    if a > 4:
        return (a - 5,), Q(1)
    # Ordered bits for cyclic pairs 23,31,12.
    return tuple(i for i in range(3) if i != a - 1), (-1) ** a / lam


def gaussian(flags, table, chart):
    terms = {}
    for row, t in table.items():
        bits = []
        for k, (a, s) in enumerate(flags):
            ids, c = monomial(row[k], s * chart[a][2])
            bits.extend(3 * k + i for i in ids)
            t *= c
        terms[tuple(bits)] = t
    z = terms[()]
    assert len(terms) == 512 and z
    for bits, t in terms.items():
        if not bits:
            continue
        # Compare every coefficient with the quadratic exponential by Pfaffian expansion.
        assert t * z == sum(
            (-1) ** (j + 1) * terms[bits[0], bits[j]] * terms[bits[1:j] + bits[j + 1 :]]
            for j in range(1, len(bits))
        )
    return z, {idx: t / z for idx, t in terms.items() if len(idx) == 2}


def pfaffian(m):
    if len(m) % 2:
        return Q(0)

    @cache
    def visit(rows):
        if not rows:
            return Q(1)
        # Expand on a sparsest variable in the surviving submatrix.
        i = min(range(len(rows)), key=lambda i: sum(bool(m[rows[i]][b]) for b in rows))
        a = rows[i]
        tail = rows[:i] + rows[i + 1 :]
        return sum(
            (
                (-1) ** (i + j) * m[a][b] * visit(tail[:j] + tail[j + 1 :])
                for j, b in enumerate(tail)
                if m[a][b]
            ),
            Q(0),
        )

    return visit(tuple(range(len(m))))


def direct(e, vertices, tables, tests):
    total = Q(0)
    for slots in product(range(8), repeat=e):
        odds = []
        weight = Q(1)
        for flags, tab in zip(vertices, tables, strict=True):
            row = tuple(
                (slots[a] if s == 1 else slots[a] ^ 4) if a < e else tests[a - e]
                for a, s in flags
            )
            weight *= tab[row]
            if not weight:
                break
            odds.extend(a for (a, s), t in zip(flags, row) if t >= 4)
        if weight:
            # Apply left derivatives starting from the last edge, then sort the survivors.
            for a in reversed(range(e)):
                weight *= (-1) ** odds.index(a)
                odds.remove(a)
            total += weight * (-1) ** sum(i > j for i, j in combinations(odds, 2))
    return total


def flow_nullity(e, momentum, vertices, chart, tests):
    # Independent columns of the conservation equations. An external potential
    # permits c0 wedge ci, a vector permits ci wedge cj with i,j nonzero.
    rows = []
    for a, p in enumerate(momentum):
        c = chart[a][0]
        for i, j in combinations(range(4), 2):
            if a >= e and (i == 0) != (tests[a - e] == 0):
                continue
            v = wedge(p, c[i], c[j])
            r = [0] * (10 * len(vertices))
            for l, flags in enumerate(vertices):
                for b, s in flags:
                    if b == a:
                        r[10 * l : 10 * (l + 1)] = [s * t for t in v]
            rows.append(r)
    return len(rows) - Mat(rows).rank()


def check(e, coincide):
    p, vertices = tree(e)
    rng = Random(12345 + e)
    while True:
        chart = [coframe(a, rng, coincide and i in (e, e + 1)) for i, a in enumerate(p)]
        tables = [vertex(flags, p, chart) for flags in vertices]
        if all(t[0, 0, 0] for t in tables):
            break
    d = 3 * len(p)
    matrix = [[Q(0)] * d for _ in range(d)]
    factor = prod(c[2] for c in chart[:e])
    for flags, table in zip(vertices, tables, strict=True):
        z, terms = gaussian(flags, table, chart)
        factor *= z
        for (i, j), t in terms.items():
            a, s = flags[i // 3]
            b, u = flags[j // 3]
            r, k = 3 * a + i % 3, 3 * b + j % 3
            matrix[r][k] += s * u * t
            matrix[k][r] -= s * u * t
    digest = sha256()
    counts = Counter()
    for tests in product((0, 4), repeat=e + 3):
        selected = [a for a in range(len(p)) if a < e or tests[a - e] == 4]
        ix = [3 * a + i for a in selected for i in range(3)]
        sub = [[matrix[i][j] for j in ix] for i in ix]
        nullity = len(ix) - Mat(sub).rank()
        assert nullity == flow_nullity(e, p, vertices, chart, tests)
        assert nullity % 2 == (e + tests.count(4)) % 2
        v = direct(e, vertices, tables, tests)
        if coincide and tests[:2] == (4, 4):
            assert not v
        assert bool(v) == (not nullity)
        value = factor * prod(chart[a][2] for a in selected if a >= e) * pfaffian(sub)
        assert v == (-1) ** (e * (e - 1) // 2) * value
        counts[nullity] += 1
        digest.update((str(tests) + str(v) + "\n").encode())
    return dict(
        e=e,
        coincident_vectors=coincide,
        nullities=dict(sorted(counts.items())),
        left_sign=(-1) ** (e * (e - 1) // 2),
        rows=sum(counts.values()),
        local_coefficients=512 * len(vertices),
        digest=digest.hexdigest(),
    )


def dense():
    # Import only the point and coframe generators. Rebuild wedge constraints here.
    import sys
    from pathlib import Path
    from flint import nmod_mat

    d = (
        Path(__file__).resolve().parents[2]
        / "explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
    )
    sys.path.insert(0, str(d))
    import pointwise as source

    sys.path.pop(0)
    result = {}
    controls = json.loads((d / "pointwise.json").read_text())
    for tag, row in controls.items():
        determinant, vertices, p, _ = source.data(list(map(int, tag)), Random(20261213))
        assert determinant == row["determinant"] != 0
        rng = Random(20261213)
        for _ in range(row["common_dense_frame"]["trial"]):
            charts = source.draw_chart(vertices, p, rng, dense=True)
        columns = []
        for a, momentum in enumerate(p):
            c = charts[a][1].tolist()
            assert int(det(momentum.tolist(), *c)) % 1009
            for i, j in sorted(combinations(range(4), 2), key=lambda ab: 0 in ab):
                v = [int(t) % 1009 for t in wedge(momentum.tolist(), c[i], c[j])]
                x = [0] * 120
                for l, flags in enumerate(vertices):
                    for b, s in flags:
                        if b == a:
                            x[10 * l : 10 * l + 10] = [s * t for t in v]
                columns.append(x)
        flow = nmod_mat(columns, 1009).transpose()
        # Eliminate all 78 internal columns once.
        assert nmod_mat(columns[:78], 1009).rank() == 78
        reduced, _ = flow.rref()
        residues = reduced.transpose().tolist()[78:]
        dims = Counter()
        for mask in range(1024):
            rows = []
            for a in range(10):
                j = 6 * a + 3 * ((mask >> a) & 1)
                rows.extend([[int(x) for x in col[78:]] for col in residues[j : j + 3]])
            defect = 30 - nmod_mat(rows, 1009).rank()
            assert (defect == 0) == bool(mask.bit_count() % 2)
            dims[defect] += 1
        result[tag] = dict(sorted(dims.items()))
    return result


if __name__ == "__main__":
    print(
        json.dumps(
            dict(trees=[check(e, r) for r in (False, True) for e in (1, 2, 3)], dense=dense()),
            indent=2,
        )
    )
