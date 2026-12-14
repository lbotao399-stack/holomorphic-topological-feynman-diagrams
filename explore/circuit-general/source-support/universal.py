"""Exact mixed-charge Schur determinants, unit failure and physical moments."""

from math import factorial, prod
import json

import sympy as s
from flint import fmpq as Q, fmpq_mat as Matrix

from verify import incidence, ladder, metric, volume


def columns(m, left, right):
    return Matrix([[m[i, j] for j in range(left, right)] for i in range(m.nrows())])


def mixed(b, cycles, c, charges, free, h):
    n = cycles.nrows()
    r = b.ncols()
    k = charges.ncols()
    m = n * h
    L = b.transpose() * Matrix(
        [[v * c[i] for v in row] for i, row in enumerate(b.tolist())]
    )
    z = L.inv() * charges
    p = Matrix([a + d for a, d in zip(z.tolist(), free.tolist())])
    v = volume(cycles, b * p)
    assert v * Matrix([[1]] * (m + 1)) == Matrix(m, 1)
    q = L.det() ** n * columns(v, 1, m + 1).det()
    # Top unknowns indexed by (cycle,vertex), then all edges except zero.
    block = Matrix(n * r + m, n * r + m)
    for a in range(n):
        for i in range(r):
            for j in range(r):
                block[a * r + i, a * r + j] = L[i, j]
            for e in range(1, m + 1):
                block[a * r + i, n * r + e - 1] = b[e, i] * cycles[a, e]
            for j in range(k):
                block[n * r + n * j + a, a * r + i] = -charges[i, j]
    for j in range(k, h):
        for a in range(n):
            for e in range(1, m + 1):
                block[n * r + n * j + a, n * r + e - 1] = v[j * n + a, e]
    assert block.det() == q

    # Solve again in cycle coordinates with the completed source.
    src = L * p
    route = b * (b.transpose() * b).inv() * src
    times = [1 / Q(x) for x in c]
    t = Matrix([[int(i == j) * x for j in range(m + 1)] for i, x in enumerate(times)])
    inner = cycles * t * cycles.transpose()
    y = route - cycles.transpose() * inner.inv() * cycles * t * route
    assert b.transpose() * y == src and cycles * t * y == Matrix(n, h)
    w = volume(cycles, y)
    for e in range(m + 1):
        d = Matrix([row[:e] + row[e + 1 :] for row in w.tolist()]).det()
        assert (-1) ** e * d * L.det() ** n == q * times[e] * prod(c)
    return q


def check_ladders():
    rows = []
    for n in range(2, 8):
        edges, F, _ = ladder(n)
        b = incidence(edges)
        cycles, _, _ = metric(edges, [Q(1)] * len(edges), F)
        c = [1 + (i * i + 3 * i + 1) % (n + 1) for i in range(len(edges))]
        src = b.transpose() * Matrix(F)
        L = b.transpose() * Matrix(
            [[v * c[i] for v in row] for i, row in enumerate(b.tolist())]
        )
        p = L.inv() * src
        # Keep the two dipoles first. The free columns here reproduce the
        # other ladder sources at this conductance.
        src = Matrix([[b1, b2, b0] for b0, b1, b2 in src.tolist()])
        p = Matrix([[b1, b2, b0] for b0, b1, b2 in p.tolist()])
        row = []
        for k in (1, 2, 3):
            q = mixed(b, cycles, c, columns(src, 0, k), columns(p, k, 3), 3)
            assert q and q.denominator == 1
            row.append(int(q))
        assert len(set(row)) == 1
        bad = b.transpose() * Matrix(
            [[int(i == j) for j in range(3)] for i in range(len(edges))]
        )
        assert mixed(b, cycles, c, bad, Matrix(b.ncols(), 0), 3) == 0
        rows.append(dict(n=n, common=row[0], signed_cofactors=4 * len(edges)))
    return rows


def theta():
    edges, F, _ = ladder(2)
    B = s.Matrix(incidence(edges).tolist())
    C = s.Matrix(metric(edges, [Q(1)] * 7, F)[0].tolist())
    S = (B.T * B)[:, [2, 4]]
    a, b, c, d, e, f, g = t = s.symbols("a b c d e f g")
    L = B.T * s.diag(*t) * B
    p = s.Matrix(s.symbols("p:5"))
    top = s.diag(L, L).row_join(
        s.Matrix.vstack(*[B.T * s.diag(*C[r, :]) for r in range(2)])[:, 1:]
    )

    def schur(A):
        # The two fixed cycle blocks here are cycle-major, so transpose
        # the row order back to component-major for the signed result.
        k = A.cols
        low = (-s.diag(A.T, A.T)).row_join(s.zeros(2 * k, 6))
        if k == 2:
            low = low.col_join(s.zeros(2, 10).row_join((C * s.diag(*(B * p)))[:, 1:]))
        return s.factor(
            (-1) ** (k * (k - 1) // 2) * top.col_join(low).det(method="domain-ge")
        )

    fixed = C * s.diag(*(B * s.eye(5)[:, 2]))
    fixed = fixed.col_join(C * s.diag(*(B * s.eye(5)[:, 4])))
    assert fixed.rank() == 2
    partial = schur(S)
    assert (
        s.expand(
            partial
            + 2
            * c
            * (a - b)
            * (d - e)
            * (f + g)
            * (f * p[0] + g * p[1])
            * (a * p[0] - a * p[2] + b * p[2] - b * p[3] + 2 * c * p[1] - 2 * c * p[3])
        )
        == 0
    )
    full = schur(S.row_join(s.eye(5)[:, 2]))
    assert s.expand(full - 2 * c * (a - b) * (d - e) * (f + g)) == 0
    return dict(edges=edges, first_two=S.tolist(), partial=str(partial), full=str(full))


def moments():
    # Path means from the three routed charges in the text.
    u, v, x, y, z, t = variables = s.symbols("u v x y z t")
    flows = [
        s.Matrix(row)
        for row in (
            (0, 0, 0),
            (2, 0, 1),
            (1, 0, 1),
            (0, 0, 0),
            (0, 2, 0),
            (0, 0, 0),
            (0, 0, -1),
        )
    ]
    means = [
        y * flows[1] + (1 - x - y) * flows[2],
        (1 - z) * flows[4],
        (1 - t) * flows[6],
    ]
    X = s.Matrix([-1, -1, 0]) + sum(means, s.zeros(3, 1))
    currents = []
    for e, j in enumerate([0, 0, 0, 1, 1, 2, 2]):
        currents.extend(list(flows[e] + [u, v, 1 - u - v][j] * X - means[j]))
    B = s.Matrix(incidence(ladder(2)[0]).tolist())
    assert (
        B.T * s.Matrix(7, 3, currents) - (B.T * B)[:, [2, 4]].row_join(s.eye(5)[:, 2])
    ).applyfunc(s.expand) == s.zeros(5, 3)
    density = 2 * v * (1 - u - v) * (y - x) * (1 - 2 * z)

    def integral(w):
        value = Q(0)
        for (i, j, k, l, m, n), coef in s.Poly(density * w, *variables).terms():
            value += Q(
                int(coef) * prod(factorial(a) for a in (i, j, k, l)),
                factorial(i + j + 2) * factorial(k + l + 2) * (m + 1) * (n + 1),
            )
        return value

    assert integral(1) == 0 and not any(map(integral, currents))
    matrix = [[str(integral(a * b)) for b in currents] for a in currents]
    assert matrix[15][16] == "1/2160"
    return dict(
        bare=0,
        first=[0] * 21,
        second=matrix,
        nonzero=sum(v != "0" for row in matrix for v in row),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(ladders=check_ladders(), theta=theta(), moments=moments()),
            indent=2,
            default=str,
        )
    )
