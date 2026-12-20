"""SU(2) spoke metric and the n=1 component from the printed functional kernel."""

from fractions import Fraction as Q
from itertools import combinations, product

from flint import fmpq_mat as Matrix


def berezin():
    # Output variables 0,1,2, input variables 3,4,5. Extract the input on the left.
    images = {}
    for pick in product(range(2), repeat=3):
        word = [i + 3 * flag for i, flag in enumerate(pick)]
        order = sorted(word, key=lambda k: (k < 3, k))
        inversions = sum(
            order.index(i) > order.index(j) for i, j in combinations(word, 2)
        )
        images[tuple(k - 3 for k in order if k >= 3)] = (
            (-1) ** (sum(pick) + inversions),
            [k for k in order if k < 3],
        )
    assert images[(0,)] == (-1, [1, 2]) and images[(1, 2)] == (1, [0])
    sign = 0
    for i, j in [((0,), (1, 2)), ((1, 2), (0,))]:
        m, u = images[i]
        n, v = images[j]
        sign += m * n * (-1) ** sum(a > b for a, b in combinations(u + v, 2))
    assert sign == -2
    return sign


def main():
    # e,h,f in the defining representation, metric -2 tr(XY).
    basis = [Matrix(a) for a in [[[0, 1], [0, 0]], [[1, 0], [0, -1]], [[0, 0], [1, 0]]]]

    def pairing(x, y):
        p = x * y
        return -2 * (p[0, 0] + p[1, 1])

    g = Matrix([[pairing(x, y) for y in basis] for x in basis])
    dual = g.inv()
    c = {
        (i, j, k): pairing(basis[i], basis[j] * basis[k] - basis[k] * basis[j])
        for i, j, k in product(range(3), repeat=3)
    }
    # Two spoke placements and the triangle volume.
    scalar = berezin()

    def sewn(metric):
        return Matrix(
            [
                [
                    scalar
                    * sum(
                        c[i, d, t] * dual[t, u] * c[j, u, e] * metric[i, j]
                        for i, j, t, u in product(range(3), repeat=4)
                    )
                    / 2
                    for e in range(3)
                ]
                for d in range(3)
            ]
        )

    literal = sewn(g)
    raised = sewn(dual * g * dual.transpose())
    assert (literal[0, 2], literal[1, 1]) == (-40, -32)
    assert raised == 2 * g
    print("SU(2) ef,hh without the inverse spoke metric", literal[0, 2], literal[1, 1])
    print("SU(2) ef,hh with the inverse spoke metric", raised[0, 2], raised[1, 1])
    # Q1=(i/2)(-i/(32 pi^2)) Qtilde1, x_23=-beta_1 and x_empty=i g c.
    factor = Q(1, 2) * Q(1, 32) * 2 * (-1) * (-1)
    assert factor == Q(1, 32)
    print("Konishi coefficient per g^2/pi^2", factor)


if __name__ == "__main__":
    main()
