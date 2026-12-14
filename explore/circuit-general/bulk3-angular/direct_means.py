"""Degree-five matrices controlling a direct-edge weight at arbitrary length."""

from itertools import combinations
from flint import fmpq_mat as Matrix
from one_square import chart, g, m, P
import json

indices = (76, 90, 95, 96, 127, 144, 149, 151, 156, 157)


def degree(k):
    return [(a, b, k - a - b) for a in range(k + 1) for b in range(k + 1 - a)]


def coefficients(forms, d):
    exps = degree(d)
    A = []
    for p in forms:
        values = p.to_dict()
        assert all(k in exps for k in values)
        A.append([values.get(k, 0) for k in exps])
    return Matrix(A)


def table(i):
    doc, _, f, h, profile = chart(i, [])
    assert f.degree() == 10
    (Y,) = g.pencil(doc)
    assert tuple(m.base.DATA[i]["edges"][15]) in ((8, 9), (9, 10), (10, 11))
    V = Matrix([sum(coefficients(row, 1).tolist(), []) for row in Y])
    assert V.rank() == 5
    for labels in combinations(range(15), 4):
        if Matrix([V.tolist()[j] for j in (*labels, 15)]).rank() == 5:
            break
    else:
        raise ValueError(i)
    X = [Y[j] for j in (*labels, 15)]
    flat = coefficients([p for row in X for p in row], 1)
    C = Matrix(
        [
            sum(([flat[4 * j + q, k] for k in range(3)] for j in range(5)), [])
            for q in range(4)
        ]
    )
    assert C.rank() == 4
    quartics = [(-1) ** j * m.cofactor(X[:j] + X[j + 1 :]) for j in range(5)]
    lin = [d * p for p in quartics for d in (m.y, m.x, m.s)]
    U = coefficients(lin, 5)
    assert U.rank() == 11 and not any((C * U).entries())
    L = [
        m.cofactor([[p for p in r[:3]] for r in rows]) * m.x * m.x
        for rows in combinations(X, 3)
    ]
    allrows = coefficients(lin + L, 5)
    assert allrows.rank() == 21
    a = P([0, 1])
    basis = [(a**p * h**q) % f for p, _, q in degree(3)]
    B = Matrix([[x[k] for k in range(10)] for x in basis])
    assert B.rank() == 10
    T = tuple(m.base.DATA[i]["edges"][15])
    z = [int(T[0] == v) - int(T[1] == v) for v in [8, 9, 10]]
    assert all(p(*z) == 0 for p in Y[15])
    return dict(
        index=i,
        direct=T,
        edges=(*labels, 15),
        real=profile["real"],
        ranks=[C.rank(), U.rank(), allrows.rank(), B.rank()],
        digest=m.digest([list(map(str, M.entries())) for M in [C, allrows, B]]),
    )


def replay():
    return [table(i) for i in indices]


if __name__ == "__main__":
    print(json.dumps(replay(), indent=1))
