"""Two-loop marked-edge calculation on neutral quiver representatives."""

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial

from jets import (
    Theory,
    Engine,
    mono,
    pmul,
    psum,
    pscale,
    padd,
    kernels,
    model,
    covariant,
)


def marked(eng, left, right):
    # Supply one decoupled species, even at the tail and odd at the head.
    th = eng.th
    aux = len(th.multiplets)
    a = (f"p{aux}", 0, 0)
    b = (f"s{aux}", 0, 0)
    A = eng.A
    if len(A.par_phi) == aux:
        A.par_phi.append(0)
    out = {}
    for edges, (moments, degree) in eng.K.items():
        if (2, 3) not in edges:
            continue
        for first, second, lv, rv in product(
            th.I_list, th.I_list, left.items(), right.items()
        ):
            rows = [first[0], second[0], lv[0] + (a,), (b,) + rv[0]]
            factor = (
                first[1]
                * second[1]
                * lv[1]
                * rv[1]
                * (-1) ** A.mono_parity(lv[0])
                / factorial(2)
            )
            pairs = []
            for i, j in edges:
                pairs.append(
                    [
                        ((i, u), (j, v))
                        for u, x in enumerate(rows[i])
                        for v, y in enumerate(rows[j])
                        if th.eta(x, y) and ((i, j) != (2, 3) or (x, y) == (a, b))
                    ]
                )
            for legs in product(*pairs):
                if len({p for pair in legs for p in pair}) != 10:
                    continue
                powers = tuple(rows[i][u][2] + rows[j][v][2] for (i, u), (j, v) in legs)
                assert sum(powers) <= degree
                sign = (-1) ** sum(rows[i][u][2] for (i, u), _ in legs)
                image = eng._term(
                    rows, [sign * factor], edges, legs, None, moments[powers]
                )
                for w, c in image.items():
                    padd(out, w, c)
    return out


def pair(A, kind, x, y, j):
    return psum(mono(A, (kind, x, j)), mono(A, (kind, y, j), coeff=-1))


def test_one(table):
    eng = model((1, -1), table)
    A = eng.A
    lift = covariant(eng, (1, -1))
    for i, j in combinations(range(4), 2):
        if i // 2 == j // 2:
            continue
        left = lift(((f"p{i}", 0, 1), (f"p{j}", 0, 0)))
        right = mono(A, (f"s{i}", 0, 0), (f"s{j}", 0, 0))
        assert not eng.Q0(left) and not eng.Q0(right)
        out = marked(eng, left, right)
        assert not eng.Q0(out)
        primitive = pmul(
            A, psum(mono(A, ("B", 0, 0)), mono(A, ("B", 1, 0))), pair(A, "c", 0, 1, 2)
        )
        expected = pscale(
            pmul(A, pair(A, "c", 0, 1, 1), pair(A, "c", 0, 1, 2)), F(-1, 6)
        )
        assert out == expected == pscale(eng.Q0(primitive), F(-1, 6))
        print(
            "species", i + 1, j + 1, "P2hat coefficient -1/6, corrected residual zero"
        )
        assert not eng.Q2(primitive)


def second_model(table, w):
    q = ((1, -1, 0, 0), (-1, 1, 0, 0), (0, 0, 1, -1), (0, 0, -1, 1))
    th = Theory(
        4,
        {},
        [(1, [{(0, 0): v} if v else {} for v in row], 0) for row in q],
        W={tuple((i, 0) for i in range(4)): w},
    )
    for i in range(4):
        padd(th.I, (("c", i, 0), ("c", i, 1)), F((-1) ** i, 2))
    th.I_list = list(th.I.items())
    return Engine(th, table, M=2)


def test_two(table):
    eng = second_model(table, 1)
    A = eng.A
    triple = mono(A, ("s0", 0, 0), ("s1", 0, 0), ("s2", 0, 0), ("p2", 0, 0))
    correction = eng.Q2(triple)
    print("quartic W with two charge directions, Q2hat coefficient -2/3")
    assert not psum(eng.Q0(correction), eng.Q2(eng.Q0(triple)))
    primitive = pmul(
        A, psum(mono(A, ("B", 0, 0)), mono(A, ("B", 1, 0))), pair(A, "c", 2, 3, 1)
    )
    primitive = pmul(A, primitive, mono(A, ("p2", 0, 0), ("p3", 0, 0)))
    assert correction == pscale(eng.Q0(primitive), F(-2, 3))
    assert correction and not eng.Q2(primitive)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    table = kernels()
    moment = table[((0, 2), (0, 3), (1, 2), (1, 3), (2, 3))][0][(1, 0, 0, 0, 0)]
    assert moment == {(2, 1, 0): F(-4, 30), (1, 2, 0): F(1, 30), (1, 1, 1): F(2, 30)}
    test_one(table)
    test_two(table)
