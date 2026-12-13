"""Direct Chern curvature in the original complex surface chart."""

import json
from itertools import product
from pathlib import Path
from sympy import Matrix, eye, diff, symbols, sqrt, trace, cancel, factor


def curvature():
    # G_{bar l,j} = d_{bar l} d_j phi, with u=phi'. Only differentiate
    # in the original coordinates. Restrict to aligned w,y after differentiating.
    a, s = symbols("a s", positive=True)
    w = Matrix(symbols("w1 w2"))
    y = Matrix(symbols("y1 y2"))
    u = sqrt(1 + a / s**2)
    g = (u * eye(2) + diff(u, s) * w * y.T).subs(s, w.dot(y))
    origin = {w[0]: 1, w[1]: 0, y[0]: s, y[1]: 0}
    at = lambda M: M.subs(origin).applyfunc(factor)
    e = at(g)
    assert cancel(e.det() - 1) == 0
    inv = e.adjugate()
    hol = [inv * at(g.diff(z)) for z in w]
    W = {}
    for i, j in product(range(2), repeat=2):
        # -d_{y_j}(G^{-1} d_{w_i} G)
        W[i, j] = (inv * (at(g.diff(y[j])) * hol[i] - at(g.diff(w[i], y[j])))).applyfunc(factor)
        assert cancel(trace(W[i, j])) == 0
    # Kähler symmetries, skew with respect to the complexified metric.
    for i, j, k, l in product(range(2), repeat=4):
        assert cancel((e * W[i, j])[l, k] - (e * W[k, j])[l, i]) == 0
        assert cancel((e * W[i, j])[l, k] - (e * W[i, l])[j, k]) == 0
    # e2 evaluated on the ordered complex coordinate pairs.
    coeff = factor(trace(W[0, 1] * W[1, 0] - W[0, 0] * W[1, 1]))
    normal = factor(coeff * (s * u) ** 6 / a**2)
    assert normal.is_Integer and normal != 0
    return dict(
        curvature=[[str(v) for v in W[key]] for key in sorted(W)],
        surface=int(normal),
        product=int(normal) ** 2,
    )


def exclusions():
    # A K3 curvature is Sym^4 with weights -4,-2,0,2,4. The complexified
    # tangent of the full product seen by one surface has two doublets.
    R = range(-4, 5, 2)
    T = [-1, 1] * 2 + [0] * 7
    W = [x + y for i, x in enumerate(T) for y in T[:i]]

    def fixed(A, B):
        c = [x + y for x, y in product(A, B)]
        return c.count(0) - c.count(2)

    derivative = [x + y for x, y in product(R, [-1, 1] * 2)]
    result = dict(vector=fixed(R, T), two_form=fixed(R, W), scalar=fixed(derivative, [0]))
    assert not any(result.values()) and len(W) == 55
    return result


if __name__ == "__main__":
    report = curvature()
    record = json.loads(
        (
            Path(__file__).resolve().parents[2]
            / "explore/sugra-11d-qme/curvature-coupling/walker/compact.json"
        ).read_text()
    )
    assert all(record[k] == report[k] for k in ("surface", "product"))
    assert record["compact_charge"] == 24 * 24
    print(json.dumps(dict(**report, holonomy_invariants=exclusions()), indent=2))
