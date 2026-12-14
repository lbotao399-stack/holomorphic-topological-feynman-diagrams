"""Four mixed active slots. Rows use k,l,p after eliminating q."""

from itertools import permutations, product
import json
from sympy import Matrix, eye, zeros


def sign(p):
    return (-1) ** sum(x > y for j, y in enumerate(p) for x in p[:j])


def colour():
    # Every length-four word and every partition into two pairs.
    indices = list(permutations(range(4)))
    for order in indices:
        for move in [(1, 2, 3, 0), (1, 0, 2, 3)]:
            assert (
                sum(sign(tuple(order[i] for i in p)) for p in [tuple(range(4)), move])
                == 0
            )
    return len(indices) * 2


def mixed():
    k, l, p = eye(3).columnspace()
    r = [k, l, p, -k - l - p]
    one = zeros(3, 4)
    # The gauge trace contributes its own permutation sign.
    for s in permutations((1, 2, 3)):
        one += Matrix.hstack(k, *(r[j] for j in s))
    assert one.rank() == 1 and one[:, 0] == 6 * k
    assert one[1:, :].rank() == 0

    def pair(a, b):
        return (a * b.T).reshape(9, 1)

    def alt(i, j):
        total = zeros(9, 1)
        for a, b, c, d in [(0, 1, 2, 3), (0, 1, 3, 2), (1, 0, 2, 3), (1, 0, 3, 2)]:
            m = [r[a], r[b], r[c], r[d]]
            u, v = m[i], m[j]
            total += (-1) ** (a + d + 1) * (pair(v, u) if a else pair(u, v))
        return total

    raw = Matrix.hstack(*(alt(i, j) for i, j in product(range(3), repeat=2)))
    t = p - r[3]
    P = pair(k, t) - pair(t, l)
    Q = pair(l, t) - pair(t, k)
    basis = Matrix.hstack(P, Q)
    coords = basis.gauss_jordan_solve(raw)[0]
    assert basis * coords == raw and coords.rank() == 2
    transverse = [3 * i + j for i in (1, 2) for j in (0, 2)]
    assert raw[transverse, :].rank() == 1 and P[transverse, :].is_zero_matrix

    # Insert at k then at l, alternating the gauge pair.
    def lift(i):
        def gauge_alt(h):
            return [h, p, r[3]][i] - [h, r[3], p][i]

        return pair(k, gauge_alt(l)) - pair(gauge_alt(k), l)

    d = Matrix.hstack(*(lift(i) for i in range(3)))
    assert d.rank() == 1 and d[:, 1] == P and d[:, 2] == -P
    test = zeros(1, 2)
    v, w = l, p
    for x in (p, p + k, -2 * p - 2 * k - l):
        y = -k - l - x
        assert (k.dot(v), l.dot(w)) == (0, 0)
        det = Matrix.hstack(k, l, x).det()
        test += det**2 * Matrix(
            [
                [
                    k.dot(v) * (x - y).dot(w) - l.dot(w) * (x - y).dot(v),
                    l.dot(v) * (x - y).dot(w) - k.dot(w) * (x - y).dot(v),
                ]
            ]
        )
    assert test == Matrix([[0, -12]]) and test * coords != zeros(1, 9)
    assert raw.rank() - (test * coords).rank() == d.rank()
    return {
        "one": one.tolist(),
        "two_basis": basis.T.tolist(),
        "two_coordinates": coords.tolist(),
        "test": test.tolist()[0],
        "ranks": [one.rank(), raw.rank(), raw[transverse, :].rank(), d.rank()],
    }


if __name__ == "__main__":
    print(json.dumps(dict(words_and_pairs=colour(), **mixed()), indent=2, default=int))
