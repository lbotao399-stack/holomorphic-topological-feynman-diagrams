"""Exact tripod moments for the remaining six-loop cores."""

from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, prod
from pathlib import Path
from flint import fmpq as F, fmpq_mat

here = Path(__file__).resolve().parent
indices = [k for k in product(range(13), repeat=3) if sum(k) <= 23]


def add(*vs):
    return tuple(map(sum, zip(*vs)))


def scale(x, v):
    return tuple(x * y for y in v)


unit = [tuple(F(int(i == j)) for i in range(7)) for j in range(7)]


def moments(a):
    A = [1 / F(str(x)) for x in a]
    S = sum(A)

    @lru_cache(None)
    def edge(k, n, p):
        # sqrt(A_i A_j) times the one-dimensional integral along axis k.
        d = S - A[k]

        def endpoint(l, r):
            return scale(A[k] ** l * S ** (-r), unit[0])

        if n:
            v = add(
                scale(2 * n - 1, edge(k, n - 1, p - 1)),
                scale(-1, endpoint(n - 1, p - 1)),
            )
            return scale(F(1, 2 * p - 1), v)
        if p < 0:
            return scale(
                F(1, -2 * p),
                add(endpoint(0, p), scale(-(2 * p + 1) * d, edge(k, 0, p + 1))),
            )
        if p == 0:
            return unit[4 + k]
        return scale(
            1 / ((2 * p - 1) * d),
            add(endpoint(0, p - 1), scale(2 * p - 2, edge(k, 0, p - 1))),
        )

    @lru_cache(None)
    def face(i, m, n, p):
        # sqrt(A_i) times the face integral with remaining coordinates j,k.
        j, k = (i + 1) % 3, (i + 2) % 3
        if m:
            return scale(
                F(1, 2 * p - 1),
                add(
                    scale(2 * m - 1, face(i, m - 1, n, p - 1)),
                    scale(-A[j] ** (m - 1), edge(k, n, p - 1)),
                ),
            )
        if n:
            return scale(
                F(1, 2 * p - 1),
                add(
                    scale(2 * n - 1, face(i, m, n - 1, p - 1)),
                    scale(-A[k] ** (n - 1), edge(j, m, p - 1)),
                ),
            )
        if p == 1:
            return unit[1 + i]

        def rim(r):
            return add(edge(j, 0, r), edge(k, 0, r))

        if p < 1:
            return scale(
                F(1, 1 - 2 * p),
                add(rim(p), scale(-(2 * p + 1) * A[i], face(i, 0, 0, p + 1))),
            )
        return scale(
            1 / ((2 * p - 1) * A[i]),
            add(rim(p - 1), scale(2 * p - 3, face(i, 0, 0, p - 1))),
        )

    result = {}
    for powers in indices:
        m = [12 - k for k in powers]
        v = add(
            *(
                scale(A[i] ** m[i], face(i, m[(i + 1) % 3], m[(i + 2) % 3], 13))
                for i in range(3)
            )
        )
        result[powers] = scale(F(4, 24 - sum(powers)), v)
    edge.cache_clear()
    face.cache_clear()
    assert not any(any(v[4:]) for v in result.values())
    return {k: v[:4] for k, v in result.items()}


def odd(n):
    if n >= -1:
        return F(prod(range(n, 0, -2)))
    return F(1, prod(range(n + 2, 0, 2)))


def coefficient(powers, a, i):
    m = 12 - powers[(i + 1) % 3]
    n = 12 - powers[(i + 2) % 3]
    return (
        4
        * odd(2 * m - 1)
        * odd(2 * n - 1)
        * odd(23 - 2 * m - 2 * n)
        * a[i] ** (sum(powers) - 24)
        / ((24 - sum(powers)) * odd(25))
    )


def laplacian(E, T, vertices):
    rows = {v: i for i, v in enumerate(vertices)}
    L = fmpq_mat(len(rows), len(rows))
    for (u, v), t in zip(E, T, strict=True):
        i, j = rows[u], rows[v]
        w = 1 / F(t)
        L[i, i] += w
        L[j, j] += w
        L[i, j] -= w
        L[j, i] -= w
    G = fmpq_mat([r[:-1] for r in L.tolist()[:-1]])
    return G, prod(T) * G.det()


def tripod(E, T, vertex):
    star = [i for i, e in enumerate(E) if vertex in e]
    assert len(star) == 3
    nb = [sum(E[i]) - vertex for i in star]
    # Put one neighbour at ground. All core vertices except vertex remain.
    vs = [v for v in range(10) if v not in [vertex, nb[2]]] + [nb[2]]
    remain = [i for i in range(15) if i not in star]
    G, U0 = laplacian([E[i] for i in remain], [T[i] for i in remain], vs)
    B = G.inv()
    i, j = [vs.index(v) for v in nb[:2]]
    a = (B[i, i] - B[i, j], B[j, j] - B[i, j], B[i, j])
    assert min(a) > 0 and U0 > 0
    for x in product((1, 2), repeat=3):
        t = list(T)
        for e, q in zip(star, x):
            t[e] = q
        z = [q + b for q, b in zip(x, a)]
        assert laplacian(E, t, range(10))[1] == U0 * sum(
            r * s for r, s in combinations(z, 2)
        )
    return star, U0, a


def transform(values, matrices, keys):
    # Separately multiply each axis of a four-column array.
    for i, M in enumerate(matrices):
        new = {}
        for v in product(range(13), repeat=2):
            line = [v[:i] + (j,) + v[i:] for j in range(13)]
            Y = fmpq_mat([list(values.get(k, (0,) * 4)) for k in line])
            new.update(
                (k, tuple(row)) for k, row in zip(line, (M * Y).tolist()) if k in keys
            )
        values = new
    return values


def quadrature(a, I):
    B = []
    for t in a:
        basis = [[F(1)] + [F(0)] * 12]
        # Coefficients of binom(xi_i-a_i-1,j).
        for j in range(1, 13):
            q = basis[-1]
            basis.append(
                [((q[k - 1] if k else 0) - (t + j) * q[k]) / j for k in range(13)]
            )
        B.append(fmpq_mat(basis))
    V = fmpq_mat(
        [
            [(-1) ** (k - j) * comb(k, j) if j <= k else 0 for k in range(13)]
            for j in range(13)
        ]
    )
    a0 = transform(I, B, I)
    weights = transform(a0, [V] * 3, I)
    # Verify all 1742 monomials independently by the full tensor product.
    test = transform(
        weights,
        [
            fmpq_mat([[(t + 1 + j) ** k for j in range(13)] for k in range(13)])
            for t in a
        ],
        set(product(range(13), repeat=3)),
    )
    assert all(test[k] == v for k, v in I.items())
    return weights


def feed(obj, data):
    for k in indices:
        obj.update((",".join(map(str, data[k])) + "\n").encode())


def check(a, records):
    I = moments(a)
    for k, v in I.items():
        assert tuple(coefficient(k, a, j) for j in range(3)) == v[1:]
    minor = fmpq_mat(
        [list(I[k]) for k in [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]]
    ).det()
    assert minor < 0
    W = quadrature(a, I)
    for record, data in zip(records, (I, W)):
        feed(record, data)
    return minor, W


def main():
    cores = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    ids = sorted(map(int, json.loads((here / "core.json").read_text())["ranks"]))
    assert len(ids) == 14
    # Connected after deletion of any two vertices.
    for g in ids:
        E = cores[g]["edges"]
        for pair in combinations(range(10), 2):
            vs = set(range(10)) - set(pair)
            R = {min(vs)}
            for _ in vs:
                for x, y in E:
                    if x in vs and y in vs and (x in R or y in R):
                        R.update((x, y))
            assert R == vs
    records = [sha256(), sha256()]
    control, W = check(tuple(map(F, (2, 3, 5))), records)
    T = list(range(1, 16))
    out = {}
    stars = sha256()
    for g in ids:
        E = cores[g]["edges"]
        for v in range(10):
            star, U0, a = tripod(E, T, v)
            stars.update((",".join(map(str, [g, v, *star, U0, *a])) + "\n").encode())
            if v == 0:
                assert star == [0, 1, 2]
                _, W = check(a, records)
                out[g] = [str(q) for q in [U0, *a]]
    return dict(
        cores=out,
        stars=140,
        residual_tests=1120,
        nodes=len(indices),
        tables=len(ids) + 1,
        moment_sha256=records[0].hexdigest(),
        rule_sha256=records[1].hexdigest(),
        star_sha256=stars.hexdigest(),
        control_minor=str(control),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
