"""Two arbitrary unsplit end depths. Exact scalar moments and signed rank-one checks."""

import json

from flint import fmpq_mat as Matrix, fmpq as Rat
from chain import HALF, merge, prefactor, square, seam, multiple, convolution, first


def order(s, m, l):
    assert s >= 1 and min(m, l) >= 0 and (m + l) % 2
    return s + (m + l - 1) // 2


def fold(depth, Q, end):
    """Effective index and scalar before powers of pi. All direct edges have index Q-5/2."""
    t = 1 + end
    factor = merge((1, t, 1))
    index = t + 2
    for _ in range(depth):
        a = Q - 5 * HALF
        assert max(a, index) < Q and a + index > Q
        factor *= merge((Q - a, Q - index))
        index += a - Q
        factor *= merge((1, index, 1))
        index += 2
    return index, factor


def scalar(s, m, l, which="bare"):
    """Omit brackets. 'left' or 'right' is the opposite-source coefficient of that terminal current."""
    h = order(s, m, l)
    assert which == "bare" or (h % 2 and which in ("left", "right"))
    e = h + (which != "bare")
    Q = e + 7 * HALF
    a, u = fold(m, Q, e - (which == "left"))
    b, v = fold(l, Q, e - (which == "right"))
    sign = (-1) ** (h * (s + 1)) if which == "bare" else -1
    result = (sign * prefactor(h) * u * v,)
    for i in range(1, s + 1):
        f = 3 * Q - a - 2 * e - 4
        result = convolution(result, square(Q, e, a, f, (0, 0, 0, 0)))
        if i < s:
            a = Q + 2 - f
            result = multiple(seam(Q, f, a, 1, 1), result)
        else:
            assert f == b
    return result


def graph(s, m, l):
    """Ordered arms, squares and links. The right terminal is c_1,d_1 at s=1."""
    k = 4 * s
    source = k + 2 * (m + l)
    edges = []

    def arm(depth, a, b, x):
        nonlocal k
        for _ in range(depth):
            edges.extend([(a, k), (k, k + 1), (k + 1, b)])
            a, b = k, k + 1
            k += 2
        edges.extend([(a, x), (x, x + 1), (x + 1, b)])

    arm(m, 0, 1, source)
    a = 4 * s - 4 if s > 1 else 2
    arm(l, a, a + 1, source + 2)
    for a in range(0, 4 * s, 4):
        edges.extend([(a, a + 2), (a, a + 3), (a + 1, a + 2), (a + 1, a + 3)])
    for a in range(0, 4 * s - 4, 4):
        c = a + 6 if a == 4 * s - 8 else a + 4
        edges.extend([(a + 2, c), (a + 3, c + 1)])
    return edges


def chart(s, m, l):
    h = order(s, m, l)
    n = 2 * h + 2
    g = m + l + 2
    size = 3 * n + 1
    edges = graph(s, m, l)
    assert len(edges) == size
    incidence = Matrix([[int(a == v) - int(b == v) for v in range(size - n)] for a, b in edges])
    chords = (*range(0, 3 * g, 3), *range(3 * g, 3 * g + 4 * s, 4), *range(3 * g + 4 * s, size, 2))
    tree = [e for e in range(size) if e not in chords]
    rows = incidence.tolist()
    M = -Matrix([rows[j] for j in chords]) * Matrix([rows[j] for j in tree]).inv()
    C = Matrix(
        [
            [int(i == e) if e in chords else M[j, tree.index(e)] for e in range(size)]
            for j, i in enumerate(chords)
        ]
    )
    orientation = (-1) ** (1 + s * (s + 1) // 2)
    tree_count = (C * C.transpose()).det()
    assert Matrix(incidence.transpose().tolist() + C.tolist()).det() == orientation * tree_count

    def linear(d):
        return [d.get(j, 0) for j in range(size)]

    def unit(j):
        return Matrix([[int(i == j) for i in range(n)]])

    columns, flow, dx = [], [], []
    for j in range(g):
        sign = 1 if j <= m else -1
        if j in (m, g - 1):
            columns.append(unit(j))
            dx.append(linear({3 * j + 1: -sign}))
            flow.extend([[1, 0], [1 + sign, 0], [1, sign]])
        else:
            columns.append(unit(j) - unit(j + 1))
            dx.append(linear({3 * j + 1: 1}))
            flow.extend([[1, 0], [0, 0], [1, sign]])
    for i in range(s):
        last = i > 0 and i == s - 1
        W = unit(0) if i == 0 else unit(m + 1) if last else -unit(g + s + i - 1)
        Z = unit(m + 1) if s == 1 else -unit(g + s + i - 1) if last else unit(g + s + i)
        sign = 1 if i == 0 else -1
        y = -1 if last else 1
        w = 1 if i == 0 or last else -1
        r = -sign * y
        flow.extend([[0, r], [-w, -r], [y, -r], [w - y, y + r]])
        for z in (-1, 1):
            columns.append(z * sign * W + unit(g + i) - z * Z)
            dx.append(linear({3 * g + 4 * i + j: Rat(1 + z * int(j >= 2), 2) for j in range(4)}))
    flow.extend([[1, 0], [-1, 1]] * (s - 1))
    assert incidence.transpose() * Matrix(flow) == Matrix(
        [[0, 0]] * (size - n - 3) + [[1, 0], [-1, 1], [-1, 0]]
    )
    H = [[x * flow[j][a] for j, x in enumerate(row)] for a in range(2) for row in C.tolist()]
    J = Matrix(H + dx)
    assert J.det() == Rat((-1) ** (h + s + l), 2**s)
    directions = J.inv().transpose().tolist()[2 * n :]
    for x, v in zip(directions, columns):
        gram = Matrix([[a * b for a, b in zip(row, x)] for row in C.tolist()]) * C.transpose()
        assert gram == v.transpose() * v
    eta = [
        (-1) ** j * Matrix([v.tolist()[0] for i, v in enumerate(columns) if i != j]).det()
        for j in range(n + 1)
    ]
    coeff = (-1) ** (s * (s + 1) // 2) * 2**s
    assert eta == [coeff] * (m + 1) + [-coeff] * (l + 1) + [coeff // 2, -coeff // 2] * s
    return int(tree_count)


def verify():
    cases = []
    for s in range(1, 6):
        for total in (1, 3, 5):
            for m in range(total + 1):
                l = total - m
                h = order(s, m, l)
                trees = chart(s, m, l)
                value = scalar(s, m, l)
                assert any(value) == (h % 2 == 0)
                if (m, l) == (1, 0) and s >= 2:
                    assert value == first(s)[0]
                if h % 2:
                    left = scalar(s, m, l, "left")
                    right = scalar(s, m, l, "right")
                    assert any(left) and any(right)
                    if (m, l) == (1, 0) and s >= 2:
                        moments = first(s)[1]
                        assert left == moments[2][2] and right == moments[6][1]
                if (s, m, l) in ((1, 1, 2), (2, 1, 2), (3, 1, 2), (4, 3, 2), (5, 2, 3)):
                    row = dict(s=s, m=m, l=l, loops=2 * h + 2, trees=trees, bare=list(map(str, value)))
                    if h % 2:
                        row.update(left=list(map(str, left)), right=list(map(str, right)))
                    cases.append(row)
    return dict(squares=[1, 2, 3, 4, 5], depth_totals=[1, 3, 5], ordered_cases=60, examples=cases)


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
