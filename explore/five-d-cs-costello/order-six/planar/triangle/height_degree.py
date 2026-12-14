"""Exact height jumps, all orthant degrees and cone Laplace transforms."""

from itertools import combinations, product
import json
from flint import fmpq, fmpq_mat as Matrix
from offsets import area, layouts, triangles


def stress(Y, T, E):
    h = len(Y) - 3

    def Z(i, j, k):
        return area(Y[i], Y[j], Y[k])

    adj = {(i, j): k for f in T for i, j, k in (f, f[1:] + f[:1], f[2:] + f[:2])}
    K = []
    for i, j in E:
        l = adj[i, j]
        r = adj[j, i]
        # Extrapolate the right plane to l, subtract g_l, divide by area.
        K.append(
            [
                fmpq(
                    int(p == i) * Z(l, j, r)
                    + int(p == j) * Z(i, l, r)
                    + int(p == r) * Z(i, j, l)
                    - int(p == l) * Z(i, j, r),
                    Z(i, j, r) * Z(i, j, l),
                )
                for p in range(3, h + 3)
            ]
        )
    B = Matrix(
        [
            [(int(a == i) - int(a == j)) * (Y[i][u] - Y[j][u]) for i, j in E]
            for u in (0, 1)
            for a in range(3, h + 3)
        ]
    )
    K = Matrix(K)
    assert B * K == Matrix(2 * h, h)
    return K, B


def load(g, E):
    x = (0, 0, 0) + g
    return Matrix(
        [
            [(int(a == i) - int(a == j)) * (x[i] - x[j]) for i, j in E]
            for a in range(3, len(x))
        ]
    )


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cones(K):
    h = K.ncols()
    # Start in positive heights. Lists of active constraints include
    # coordinate walls. Every proper cut vertex comes from a cut edge.
    rays = {
        tuple(int(i == j) for j in range(h)): ((1 << h) - 1) ^ (1 << i)
        for i in range(h)
    }
    for m, row in enumerate(K.tolist(), h):
        val = {u: dot(u, row) for u in rays}
        new = {
            u: s | ((1 << m) if not val[u] else 0)
            for u, s in rays.items()
            if val[u] >= 0
        }
        for u, du in val.items():
            if du <= 0:
                continue
            for v, dv in val.items():
                if dv >= 0:
                    continue
                common = rays[u] & rays[v]
                if any(
                    w != u and w != v and (s & common) == common
                    for w, s in rays.items()
                ):
                    continue
                r = tuple((du * y - dv * x) / (du - dv) for x, y in zip(u, v))
                assert r not in new
                new[r] = common | (1 << m)
        rays = new

    def split(points, d):
        if len(points) == d:
            yield list(points)
            return
        p = points[0]
        faces = set()
        for m in range(4 * h):
            if rays[p] & (1 << m):
                continue
            face = tuple(u for u in points if rays[u] & (1 << m))
            if len(face) >= d - 1 and face not in faces:
                faces.add(face)
                if Matrix(face).rank() == d - 1:
                    for cell in split(face, d - 1):
                        yield [p] + cell

    if len(rays) >= h and Matrix(list(rays)).rank() == h:
        yield from split(tuple(rays), h)


def sgn(a):
    return int(a > 0) - int(a < 0)


def test(h):
    Y = [
        (0, 0),
        (1009, 0),
        (0, 1009),
        (168, 629),
        (47, 171),
        (301, 94),
        (901, 1),
        (345, 472),
        (436, 513),
    ][: h + 3]
    concave = tuple(1009 * (x + y) - x * x - y * y for x, y in Y[3:])
    others = [
        (1, 397, 53, 613, 73, 487),
        (13, -19, 409, -283, 367, 137),
        (-211, 557, -359, -701, 271, 521),
    ]
    directions = [concave] + [g[:h] for g in others]
    tau = (-1) ** (h * (h + 1) // 2)
    signs = list(product((-1, 1), repeat=h))
    goals = Matrix(
        [[a * b for a, b in zip(s, (23, 2657, 3121, 4831, 2917, 5129))] for s in signs]
    ).transpose()
    counts = [[0] * len(signs) for _ in directions]
    absolute = [[0] * len(signs) for _ in directions]
    lap = [fmpq(0) for _ in directions]
    total = regular = pieces = 0
    for i, p, s, E, T in layouts(Y, triangles(h)):
        K, B = stress(Y, T, E)
        orient = s * sgn(Matrix(K.transpose().tolist() + B.tolist()).det())
        assert orient == tau
        total += 1
        cells = list(cones(K))
        regular += bool(cells)
        pieces += len(cells)
        for n, g in enumerate(directions):
            M = load(g, E) * K
            assert M == M.transpose()
            if n == 0:
                assert all(
                    Matrix([row[:k] for row in M.tolist()[:k]]).det() > 0
                    for k in range(1, h + 1)
                )
            delta = M.det()
            assert delta
            for j, t in enumerate((K * M.solve(goals)).transpose().tolist()):
                if min(t) >= 0:
                    assert min(t) > 0 and cells
                    counts[n][j] += orient * sgn(delta)
                    absolute[n][j] += 1
            # Evaluate each simplex integral in height coordinates using
            # the product of its one-dimensional Laplace transforms.
            for face in cells:
                V = Matrix(face)
                det = V.det()
                assert det
                a = abs(det) * delta * orient
                for c in (V * M).tolist():
                    d = dot(c, g)
                    assert d > 0
                    a /= d
                lap[n] += a
    checks = []
    for n, g in enumerate(directions):
        factor = 1
        for z in g:
            factor *= z
        for j, b in enumerate(signs):
            expect = all(s * x > 0 for s, x in zip(b, g))
            assert counts[n][j] == tau * sgn(factor) * expect
            if n == 0:
                assert absolute[n][j] == expect
        assert lap[n] * factor == tau
        checks.append(
            dict(
                g=g,
                laplace=str(lap[n]),
                multiplicity=sum(absolute[n]),
                max_multiplicity=max(absolute[n]),
            )
        )
    return dict(
        order=h,
        positions=Y[3:],
        layouts=total,
        positive=regular,
        cones=pieces,
        orthants=len(signs),
        checks=checks,
    )


if __name__ == "__main__":
    print(json.dumps([test(h) for h in range(1, 7)], indent=2))
