"""The distinguished disk slot at genus zero and four total atoms."""

from functools import cache
from itertools import combinations, permutations

import sympy as sp

SLOTS = tuple(range(4))
EDGES = list(permutations(SLOTS, 2))
RELATIONS = sp.Matrix(
    [[int(e[side] == v) for e in EDGES] for side in range(2) for v in SLOTS]
)
BASIS = sp.Matrix.hstack(*RELATIONS.nullspace())
TRIPLES = list(combinations(range(BASIS.cols), 3))


def image(word, permutation):
    return tuple((permutation[i], permutation[j]) for i, j in word)


@cache
def wedge(word):
    block = BASIS.extract([EDGES.index(e) for e in word], range(BASIS.cols))
    return sp.Matrix([block.extract(range(3), ix).det() for ix in TRIPLES])


def orbit(word, n):
    terms = [wedge(image(word, p + SLOTS[n:])) for p in permutations(range(n))]
    return sum(terms, sp.zeros(len(TRIPLES), 1))


def fixed_dimension(n):
    # Exterior-cube character of the off-diagonal edge representation minus
    # its two standard row/column modules and one copy of the constants.
    vals = []
    for p in permutations(range(n)):
        perm = p + SLOTS[n:]
        power = SLOTS
        traces = []
        for _ in range(3):
            power = tuple(perm[i] for i in power)
            t = sum(i == j for i, j in enumerate(power))
            traces.append(t * t - 3 * t + 1)
        t, u, v = traces
        vals.append((t**3 - 3 * t * u + 2 * v) // 6)
    return sp.Rational(sum(vals), len(vals))


def polarization():
    # The four labelled momenta have sum zero and span dimension three.
    eye = sp.eye(5)
    q = [eye.row(i) for i in range(3)]
    q.append(-sum(q, sp.zeros(1, 5)))
    planes = [sp.Matrix.hstack(*p.nullspace()) for p in q]
    top = sp.Matrix.hstack(*planes)
    edges = sp.Matrix.vstack(
        *[
            sp.Matrix.hstack(
                *(q[j] * a if l == i else sp.zeros(1, 4) for l, a in enumerate(planes))
            )
            for i, j in EDGES
        ]
    )
    assert (top.rank(), edges.rank(), top.col_join(edges).rank()) == (5, 8, 10)
    assert top.col_join(RELATIONS * edges).rank() == 5
    return top, edges


def main():
    assert RELATIONS.rank() == 7 and BASIS.cols == 5
    assert (fixed_dimension(3), fixed_dimension(4)) == (3, 1)
    print("edge quotient 5, exterior cube 10, invariant dimensions 3 and 1")
    word = ((0, 1), (0, 2), (1, 0))
    marked = orbit(word, 3)
    assert not marked.is_zero_matrix
    assert orbit(word, 4).is_zero_matrix
    print("marked sum", *marked)
    print("unmarked sum zero")
    top, edges = polarization()
    # Find eight independent columns for a nonzero exterior evaluation.
    for columns in combinations(range(top.cols), 8):
        if top.extract(range(5), columns).rank() < 5:
            continue
        value = 0
        for p in permutations(range(3)):
            rows = [EDGES.index(e) for e in image(word, p + (3,))]
            m = top.col_join(edges.extract(rows, range(16)))
            value += m.extract(range(8), columns).det()
        if value:
            ranks = [sum(col // 4 == j for col in columns) for j in SLOTS]
            r = 5 - ranks[-1]
            assert r + sum(4 - k for k in ranks[:3]) == 9
            assert 3 + r + sum(5 - k for k in ranks[:3]) == 15
            print("polarization columns", *columns, "ranks", *ranks, "value", value)
            assert columns == (0, 1, 2, 3, 4, 5, 8, 9)
            positions = []
            for mark in SLOTS:
                ans = 0
                for i, j, k in permutations(t for t in SLOTS if t != mark):
                    indices = [EDGES.index(e) for e in ((i, j), (i, k), (j, i))]
                    matrix = top.col_join(edges.extract(indices, range(16)))
                    ans += matrix.extract(range(8), columns).det()
                positions.append(ans)
            assert positions == [2, 2, 2, -6]
            e1, e2, e3, e4, e5 = [sp.eye(5).row(i) for i in range(5)]
            p5 = -e1 - e2 - e3 - e2 - e1 - e4 - e5
            assert sp.Matrix.vstack(e2, e1, e4, e5, p5).det() == 1
            print("four marks", *positions, "difference", positions[0] - positions[3])
            break
    else:
        raise AssertionError("missing nonzero polarization")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
