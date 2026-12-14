"""Binary multiplication and exceptional charge tests on asymmetric Z5 graphs."""

import json
import sympy as sp
from flint import nmod_poly
from z5_general import load, minors, algebra, supports, primitive, Z


def multiply(index, ratio, determinant_sign=1):
    E, I = load(index)
    # Relation between the last two channels. Only source 8 contributes.
    for w in E:
        for i in range(0, 12, 4):
            assert w[i + 2] * ratio[0] == w[i + 3] * ratio[1]
            if i:
                assert w[i + 2] == 0
    assert E[I[4]][2] and all(E[j][2] == 0 for j in I[:4])
    low = sp.Matrix([E[j] for j in I[:4]])
    A = low[:, [0, 4, 8]]
    B = low[:, [1, 5, 9]]

    # L B has first row zero and L A has last row zero. The remaining
    # rows agree after shifting one position.
    def at(i, M):
        return sp.Matrix.hstack(*[M.T if t == i else sp.zeros(3, 4) for t in range(4)])

    system = sp.Matrix.vstack(
        at(0, B), at(3, A), *[at(i, A) - at(i + 1, B) for i in range(3)]
    )
    (u,) = system.nullspace()
    L = sp.Matrix(4, 4, primitive([str(v) for v in u]))
    assert L.det()
    T = (L * A)[:3, :]
    assert T.det()
    assert L * A == sp.Matrix.vstack(T, sp.zeros(1, 3))
    assert L * B == sp.Matrix.vstack(sp.zeros(1, 3), T)
    f = primitive([str(x) for x in T.inv()[0, :]])
    d = f[0] * f[2] - f[1] * f[1]
    assert determinant_sign in (-1, 1) and determinant_sign * d > 0
    mask = [i for i, r in enumerate(E) if r[2]]
    assert mask == list(range(10, 16))
    return dict(
        index=index,
        ratio=ratio,
        basis=I,
        L=[[int(z) for z in r] for r in L.tolist()],
        functional=f,
        determinant=d,
    )


def exceptional():
    E, I = load(96)
    S = [E[j] for j in I]
    assert Z(minors(S, 3, 4)).rank() == 10
    q = algebra(minors(S, 4, 4), 4)
    assert q["real"] == 10
    for p, expected in [(7, [1, 2, 7]), (19, [1, 9]), (61, [10])]:
        f = nmod_poly([x % p for x in q["polynomial"]], p)
        assert sorted(g.degree() for g, e in f.factor()[1] if e == 1) == expected
    # The other degree-ten orbit has six real points. The two
    # orbits are disjoint by transitivity and this discrepancy.
    F = load(127)[0]
    common = sorted(set(supports(96, E)) & set(supports(127, F)))
    assert len(common) == 840
    return dict(
        index=96, basis=I, exceptional=q, common_127=len(common), first=common[0]
    )


if __name__ == "__main__":
    print(
        json.dumps(
            [
                multiply(73, (-12832, 2114595)),
                multiply(75, (-36, 121765)),
                exceptional(),
            ],
            indent=1,
        )
    )
