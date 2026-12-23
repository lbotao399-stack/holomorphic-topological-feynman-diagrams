"""Exact Ward singlets at nine and ten slots on balanced waves."""

from itertools import combinations

from sympy import Matrix, eye

basis = list(eye(5).columnspace())
a, b, c, d, e = basis
f = [x * y.T - y * x.T for x, y in combinations(basis, 2) if x in (d, e) or y in (d, e)]


def test(n):
    p = [e, e, e, d, d, d, d + a, e]
    if n == 10:
        p.append(d)
    p.append(-sum(p[1:], p[0]))
    u = [a, b, c, a, b, c, d - a, a][: n - 2]
    h = [Matrix([Matrix.hstack(q, a, b, c, r).det() for r in basis]) for q in p]
    assert all(q.dot(v) == 0 for q, v in zip(p, h))
    assert all(q.dot(v) == 0 for q, v in zip(p, u))
    rows = []
    for i, x in enumerate(u):
        row = [h[i].dot(g * x) for g in f]
        if n == 10:
            row.append(h[i].dot((p[8] * a.T - a * p[8].T) * x) if i == 7 else 0)
        rows.append(row)
    alpha = [e, d] if n == 10 else [d, d]
    left = Matrix(rows).det()
    right = alpha[0].dot(h[-2]) * alpha[1].dot(h[-1])
    print("Ward slots", n, "det", left, "value", left * right)
    assert left * right


for n in [9, 10]:
    test(n)
