"""Maximal quadratic-soft layer of the symmetric fivefold trace and its variation."""

from itertools import combinations, combinations_with_replacement, permutations
from random import Random
from flint import nmod_mat, fmpz_mat
from math import comb, factorial
from fractions import Fraction
import json

P = 1009
edges = list(combinations(range(5), 2))
actions = [
    [edges.index(tuple(sorted((s[i], s[j])))) for i, j in edges]
    for s in permutations(range(5))
]


def orbits(size):
    remaining = set(combinations_with_replacement(range(10), size))
    table = {}
    for word in sorted(remaining):
        if word not in remaining:
            continue
        orbit = sorted({tuple(sorted(s[i] for i in word)) for s in actions})
        assert set(orbit) <= remaining
        remaining.difference_update(orbit)
        assert word == orbit[0]
        table[word] = orbit
    assert not remaining
    return table


def burnside(size):
    total = 0
    for a in actions:
        done = set()
        p = [1] + [0] * size
        for i in a:
            if i in done:
                continue
            n = 0
            while i not in done:
                done.add(i)
                i = a[i]
                n += 1
            for j in range(n, size + 1):
                p[j] += p[j - n]
        total += p[-1]
    assert total % 120 == 0
    return total // 120


def points(N):
    rng = Random(20261214)
    for _ in range(N):
        p = nmod_mat([[rng.randrange(-10, 11) for i in range(4)] for _ in range(5)], P)
        g = p.transpose() * p
        assert g.det()
        h = g.inv()
        for i, j in list(combinations(range(4), 2))[:-1]:
            t = nmod_mat(4, 4, P)
            t[i, j] = t[j, i] = 1
            t[2, 3] = t[3, 2] = -1
            v = p * h * t * ((P + 1) // 2)
            assert p.transpose() * v + v.transpose() * p == t
            yield g, h, t


def d(B, i, j):
    return int(B[i, i]) + (int(B[j, j]) - 2 * int(B[i, j]) if j < 4 else 0)


def rows(n, table):
    M = len(table)
    C = []
    for g, h, t in points((M + 4) // 5 + 1):
        db = -h * t * h
        z = [d(h, *e) % P for e in edges]
        dz = [d(db, *e) % P for e in edges]
        rho = sum(int(h[i, j]) * int(t[j, i]) for i in range(4) for j in range(4)) % P
        determinant = int(g.det())
        row = []
        for orbit in table.values():
            out = 0
            for word in orbit:
                y = 1
                derivative = n * rho
                for i in word:
                    derivative = (derivative * z[i] + y * dz[i]) % P
                    y = y * z[i] % P
                out += derivative
            row.append(out * pow(determinant, n, P) % P)
        C.append(row)
    m = nmod_mat(C, P).transpose()
    r, rank = m.rref()
    assert rank == M
    pivots = [next(j for j in range(len(C)) if r[i, j]) for i in range(M)]
    minor = int(nmod_mat([C[i] for i in pivots], P).det())
    assert minor
    return dict(
        genus=n,
        dimension=M,
        points=1 + max(pivots) // 5,
        minor=minor,
        pivots=pivots if pivots != list(range(M)) else "initial",
    )


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def scale(t, a):
    return tuple(t * x for x in a)


def fixture():
    rng = Random(1404)

    def row():
        return tuple(rng.randint(-2, 3) for _ in range(5))

    p = [row() for i in range(4)]
    p.append(tuple(-sum(c) for c in zip(*p)))
    v = [(0,) * 5 for i in range(5)]
    for i, j in edges:
        m = [p[i], p[j], row(), row()]
        k = [
            (-1) ** l * int(fmpz_mat([x[:l] + x[l + 1 :] for x in m]).det())
            for l in range(5)
        ]
        v[i] = add(v[i], k)
        v[j] = add(v[j], scale(-1, k))
    assert not any(map(sum, zip(*v))) and not any(dot(x, y) for x, y in zip(p, v))
    q = [row() for i in range(7)]
    return p, v, q


def direct(table, p, v, q):
    """Differentiate the actual six-dyad assignment in every fused trace."""
    out = [0] * len(table)
    for s in range(7):
        x = [add(t, scale(dot(q[s], w), q[s])) for t, w in zip(p, v)]

        def symbol(omit, extras):
            def d(A):
                return int(
                    fmpz_mat(
                        [a for l, a in enumerate(A) if l not in omit]
                        + [q[l] for l in extras]
                    ).det()
                )

            a = d(p)
            return a * a, 2 * a * (d(x) - a)

        others = [i for i in range(7) if i != s]
        singles = {i: symbol([0], [i]) for i in others}
        pairs = {
            (i, j): [symbol(edge, [i, j]) for edge in edges]
            for i, j in permutations(others, 2)
        }
        for i, j, k, l, m, n in permutations(others):
            if i > j or k > l or m > n:
                continue
            A, da = singles[i]
            B, db = singles[j]
            ab = A * B
            dab = A * db + B * da
            left = pairs[k, l]
            right = pairs[m, n]
            for z, orbit in enumerate(table.values()):
                for e, f in orbit:
                    C, dc = left[e]
                    D, dd = right[f]
                    out[z] += dab * C * D + ab * (C * dd + D * dc)
    return [Fraction(8 * w, 4 * factorial(7)) for w in out]


def diagonal(table, p, v, q):
    """Polarize the bordered determinants by subset differences and scalar interpolation."""
    out = [0] * len(table)
    d = 28
    weights = [-sum(Fraction(1, i) for i in range(1, d + 1))] + [
        Fraction((-1) ** (i - 1) * comb(d, i), i) for i in range(1, d + 1)
    ]
    for mask in range(1, 128):
        H = [
            [
                sum(q[s][i] * q[s][j] for s in range(7) if mask >> s & 1)
                for j in range(5)
            ]
            for i in range(5)
        ]
        r = [tuple(dot(h, w) for h in H) for w in v]
        for t, weight in enumerate(weights):
            x = [add(a, scale(t, b)) for a, b in zip(p, r)]

            def mu(omit):
                y = [a for i, a in enumerate(x) if i not in omit]
                rows = [a + list(b) for a, b in zip(H, zip(*y))]
                rows.extend(list(scale(-1, b)) + [0] * len(y) for b in y)
                return int(fmpz_mat(rows).det())

            factor = (-1) ** (7 - mask.bit_count()) * weight * mu([4]) ** 2
            b = [mu(e) for e in edges]
            for z, orbit in enumerate(table.values()):
                out[z] += factor * sum(b[e] * b[f] for e, f in orbit)
    return [v / factorial(7) for v in out]


def split():
    table = orbits(2)
    p, v, q = fixture()
    x = direct(table, p, v, q)
    assert all(x)
    y = diagonal(table, p, v, q)
    assert x == y, (x, y)
    return dict(p=p, v=v, q=q, coefficients=list(map(str, x)))


def run():
    records = []
    for n in range(3, 10):
        table = orbits(n - 2)
        assert burnside(n - 2) == len(table)
        records.append(rows(n, table))
    return dict(ranks=records, polarization=split())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
