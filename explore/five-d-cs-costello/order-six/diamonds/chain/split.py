"""Split innermost marked paths on either or both ends of the nested square chain."""

from fractions import Fraction as Q
from itertools import product
from math import prod
from random import Random
from runpy import run_path
import json
from flint import fmpq_mat as Matrix

from chain import HERE, HALF, prefactor, convolution, square, seam, multiple, merge
from arms import graph, order, fold, scalar


def marked(s, m, l, left, right):
    edges = graph(s, m, l)
    for start, flag, depth in ((0, left, m), (3 * m + 3, right, l)):
        assert flag in (0, 1) and depth >= flag
        if flag:
            pos = start + 3 * (depth - 1)
            incoming, (a, b), outgoing, (_, u), (_, v), _ = edges[pos : pos + 6]
            edges[pos : pos + 6] = [incoming, (a, u), (u, b), outgoing, (a, v), (v, b)]
    return edges


def direct_moment(depth, split, h, a, b):
    """One side at e=h+a+b, receiving a times and transmitting b times."""
    e = h + a + b
    q = e + 7 * HALF
    w = e - a
    g, v = fold(depth, q, w)
    if not split:
        return g, v
    c = a % 2
    # Restore factors of pi only after the two sides and all tetrahedra.
    k = w + c
    coeff = Q(2, (k + 1) * (k + 2)) * merge((3 * HALF, 3 * HALF))
    if c:
        coeff *= (w + HALF) / q
    coeff *= merge((1, w + HALF, 1))
    index = w + 5 * HALF
    for _ in range(depth - 1):
        coeff *= merge((5 * HALF, q - index))
        index -= 5 * HALF
        coeff *= merge((1, index, 1))
        index += 2
    assert index == g
    ratio = (
        Q(1, 4) / merge((5 * HALF, a + HALF))
        if not c
        else (w + 1) * (w + HALF) / (4 * (w + 3) * q * merge((5 * HALF, a + HALF)))
    )
    assert coeff == ratio * v
    return g, coeff


def witness(s, m, l, left, right, a, b):
    """Opposite powers a,b, plus the local correction in split.md when needed."""
    assert min(m - left, l - right, a, b) >= 0
    h = order(s, m, l)
    e = h + a + b
    assert e % 2 == 0
    q = e + 7 * HALF
    x, u = direct_moment(m, left, h, a, b)
    y, v = direct_moment(l, right, h, b, a)
    parity = h * (s + 1) + (h + 1) * (left + right) + (s + right) * a + (s + left) * b
    result = ((-1) ** parity * prefactor(h) * u * v,)
    for i in range(1, s + 1):
        f = 3 * q - x - 2 * e - 4
        result = convolution(result, square(q, e, x, f, (0,) * 4))
        if i < s:
            x = q + 2 - f
            result = multiple(seam(q, f, x, 1, 1), result)
        else:
            assert f == y
    return result


def raw(direct, s, m, l, left, right):
    edges = marked(s, m, l, left, right)
    h = order(s, m, l)
    t = Random(6901 * s + 750 * m + 31 * l + 2 * left + right).sample(range(1, 73), len(edges))
    sources = ((1, 0), (-1, 1), (2, 3), (-2, -4))
    actual, U, _ = direct(edges, list(map(Q, t)), sources)
    g = m + l + 2
    squares = prod(t[j] * t[j + 3] - t[j + 1] * t[j + 2] for j in range(3 * g, 3 * g + 4 * s, 4))

    def side(start, depth, split):
        pos = start + 3 * (depth - split)
        direct = prod(t[j + 1] for j in range(start, pos, 3))
        if split:
            a, b, c, d = [t[pos + j] for j in (1, 2, 4, 5)]
            return direct * (a * d - b * c), direct * (a + b + c + d), pos
        return direct * t[pos + 1], direct, pos

    x, d, i = side(0, m, left)
    y, f, j = side(3 * (m + 1), l, right)
    parity = h * (s + 1) + (h + 1) * (left + right)
    value = (-1) ** parity * prefactor(h) * (-2) ** (h + 1) * (squares * x * y) ** h
    assert value and actual * U ** (h + 3) == value
    # Recompute both source-transfer directions at unit antisymmetric inputs.
    N = 2 * (2 * h + 2) + 1
    B = Matrix([[int(k == a) - int(k == b) for k in range(N)] for a, b in edges])
    W = Matrix([[z / u for z in row] for row, u in zip(B.tolist(), t)])
    Y = W * (B.transpose() * W).inv() * Matrix([[0, 0]] * (N - 3) + [[1, 0], [-1, 0], [0, 1]])
    assert Q(str(Y[i, 1])) * U == (-1) ** (s + right) * d * y * squares
    assert Q(str(Y[j, 0])) * U == (-1) ** (s + left) * f * x * squares
    for slot, flag, w, arm, axis in ((i, left, x, d, 0), (j, right, y, f, 1)):
        effective = Matrix([W.tolist()[slot]])
        edge = Matrix([B.tolist()[slot]])
        derivative = (1 - (effective * (B.transpose() * W).inv() * edge.transpose())[0, 0]) / t[slot]
        assert Q(str(Y[slot, axis])) == (-1) ** (flag + 1) * Q(w, arm) * Q(str(derivative))
    return int(U)


def verify():
    direct = run_path(str(HERE.parents[4] / "notes/reviews/2026-12-13-towers.py"))["direct"]
    rows = []
    for s, m, l in ((1, 1, 0), (2, 1, 0), (1, 1, 2), (2, 1, 2), (2, 2, 1), (3, 1, 2)):
        h = order(s, m, l)
        for x, y in product(range(min(1, m) + 1), range(min(1, l) + 1)):
            if not (x or y):
                continue
            U = raw(direct, s, m, l, x, y)
            a, b = (0, 0) if h % 2 == 0 else (0, 1) if x and not y else (1, 0)
            result = witness(s, m, l, x, y, a, b)
            assert any(result)
            if h % 2 == 0:
                assert result == multiple(Q(-2, 3) ** (x + y), scalar(s, m, l))
            elif x + y == 1:
                assert result == multiple(Q(-2, 3), scalar(s, m, l, "left" if a else "right"))
            rows.append(
                dict(
                    s=s,
                    m=m,
                    l=l,
                    split=[x, y],
                    U=U,
                    first_order=a + b + x * (a % 2) + y * (b % 2),
                    coefficient=list(map(str, result)),
                )
            )
    paired = witness(1, 1, 2, 1, 1, 1, 1)
    assert any(paired)
    return dict(cases=rows, two_self_witness=list(map(str, paired)))


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
