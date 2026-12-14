"""Independent invariant counts and scalar placements for the degree-one obstruction."""

from itertools import product, combinations, permutations
from math import prod
import json
from flint import fmpz_mat


def parity(p):
    return (-1) ** sum(a > b for a, b in combinations(p, 2))


def colors(n, alt):
    # SO(8): exterior-square generators. Impose all diagonal determinant-one
    # signs, then signed lifts of adjacent coordinate transpositions.
    axes = range(8)
    edges = list(combinations(axes, 2))

    def eligible(word):
        m = 0
        for a, b in word:
            m ^= (1 << a) | (1 << b)
        return m in (0, 255)

    words = combinations(edges, n) if alt else product(edges, repeat=n)
    left = {w for w in words if eligible(w)}
    count = len(left)
    moves = []
    for i in range(7):
        p = list(axes)
        p[i], p[i + 1] = p[i + 1], p[i]
        moves.append(
            {
                (a, b): (
                    tuple(sorted((p[a], p[b]))),
                    (-1) ** ((a == 0) + (p[a] > p[b])),
                )
                for a, b in edges
            }
        )
    plus = minus = 0
    while left:
        w = left.pop()
        seen = {w: 1}
        todo = [w]
        possible = True
        while todo:
            v = todo.pop()
            for g in moves:
                w, s = zip(*(g[x] for x in v))
                y = seen[v] * prod(s)
                if alt:
                    y *= parity(w)
                    w = tuple(sorted(w))
                if w not in seen:
                    seen[w] = y
                    todo.append(w)
                    left.remove(w)
                elif seen[w] != y:
                    possible = False
        if possible:
            plus += 1
        else:
            minus += 1
    return [count, plus, minus]


I = range(3)
E = tuple(tuple(int(i == j) for i in I) for j in I)
K = E + ((-1, -1, -1),)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def det(x, y, z):
    return sum(parity(p) * x[p[0]] * y[p[1]] * z[p[2]] for p in permutations(I))


def tr(b):
    return product(
        *[
            ([v for v in E if not dot(v, K[i])] if i < 3 else [(1, 0, -1), (0, 1, -1)])
            for i in range(b)
        ]
    )


def ranks(b):
    # All multilinear contractions on the independent covectors, with the
    # gauge character of the physical invariant.
    tests = list(product(E, repeat=b))
    transverse = list(tr(b))
    rows = [[] for _ in tests + transverse]
    for choice in product(I, repeat=b):
        for row, u in zip(rows, tests + transverse):
            row.append(
                sum(
                    parity(v)
                    * parity(g) ** (b == 2)
                    * prod(dot(u[v[i]], K[(v + g)[j]]) for i, j in enumerate(choice))
                    for v in permutations(range(b))
                    for g in permutations(range(b, 4))
                )
            )
    return [
        len(tests),
        len(transverse),
        fmpz_mat(rows[: len(tests)]).rank(),
        fmpz_mat(rows[len(tests) :]).rank(),
    ]


def poly(v, w, k, l, p, q):
    t = tuple(i - j for i, j in zip(p, q))
    return [
        det(k, l, p) ** 2 * (dot(v, r) * dot(w, t) - dot(w, s) * dot(v, t))
        for r, s in ((k, l), (l, k))
    ]


def scalar():
    # Scalar placement in a triple with the other three momenta retained.
    seed = [(0, 0, 1), (1, 0, 0), (1, 2, 0)]
    M = []
    for u in product(E, repeat=4):
        row = []
        for z in seed:
            s = 0
            for i in range(4):
                for v in permutations([j for j in range(4) if j != i]):
                    s += (
                        parity((i,) + v)
                        * dot(u[i], K[i])
                        * det(*(K[j] for j in v)) ** 2
                        * prod(dot(u[v[r]], K[v[z[r]]]) for r in I)
                    )
            row.append(s)
        M.append(row)
    test = [tuple(map(int, w)) for w in ["0001", "0010", "0012"]]
    cols = [M[list(product(I, repeat=4)).index(w)] for w in test]
    assert fmpz_mat(M).rank() == 3 and cols == [[0, 1, 0], [2, 0, 0], [2, -1, 3]]
    for v, w in product(E, repeat=2):
        t = tuple(a - b for a, b in zip(K[2], K[3]))
        s = sum(
            (-1) ** i
            * dot([v, w][i], K[i])
            * dot([v, w][1 - i], t)
            * det(K[1 - i], K[2], K[3]) ** 2
            for i in range(2)
        )
        assert s == poly(v, w, *K)[0]
    for v in E:
        assert dot(v, K[0]) * det(*K[1:]) ** 2 == dot(v, K[0]) * det(*K[:3]) ** 2
    return cols


def generator(i, j):
    return fmpz_mat(
        [
            [int(a == i and b == j) - int(a == j and b == i) for b in range(8)]
            for a in range(8)
        ]
    )


def ward():
    v, w = E[1], E[2]
    k, l = E[:2]
    p = [(1, 0, 1), (0, 1, 1), (-2, -2, -2)]
    assert not dot(v, k) and not dot(w, l) and not any(map(sum, zip(k, l, *p)))
    c = [generator(0, 1), generator(1, 2), generator(2, 0)]
    terms = []
    for i, j, h in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        q = tuple(x + y for x, y in zip(p[i], p[j]))
        m = (c[i] * c[j] - c[j] * c[i]) * c[h]
        f = int(sum(m[t, t] for t in range(8)))
        terms.append([f, *poly(v, w, k, l, q, p[h])])
    total = [sum(r[0] * r[i] for r in terms) for i in (1, 2)]
    assert total == [0, 24]
    return dict(terms=terms, total=total)


def run():
    color = [colors(2, False), colors(3, False), colors(4, True)]
    assert [v[1] for v in color] == [1, 1, 0]
    entries = {b: ranks(b) for b in (1, 2, 4)}
    assert [r[2:] for r in entries.values()] == [[1, 0], [2, 1], [3, 0]]
    return dict(color=color, ranks=entries, scalar=scalar(), ward=ward())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
