"""Moving mixed shift, exact unrestricted jets with the gauge anchor varied."""

from itertools import combinations_with_replacement
from hashlib import sha256
import json
from flint import fmpz_mpoly_ctx


class Jet:
    """Ordinary Taylor derivatives through order two."""

    def __init__(self, x, dx, d2x):
        self.x = x
        self.d = dx
        self.h = d2x

    def diff(self, i):
        return Jet(self.d[i], self.h[i], [[0] * 3 for _ in I])

    def __add__(self, y):
        return Jet(
            self.x + y.x,
            [self.d[i] + y.d[i] for i in I],
            [[self.h[i][j] + y.h[i][j] for j in I] for i in I],
        )

    def __neg__(self):
        return Jet(-self.x, [-x for x in self.d], [[-x for x in r] for r in self.h])

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        return Jet(
            self.x * y.x,
            [self.x * y.d[i] + y.x * self.d[i] for i in I],
            [
                [
                    self.x * y.h[i][j]
                    + y.x * self.h[i][j]
                    + self.d[i] * y.d[j]
                    + self.d[j] * y.d[i]
                    for j in I
                ]
                for i in I
            ],
        )


I = range(3)
pairs = list(combinations_with_replacement(I, 2))
ctx = fmpz_mpoly_ctx.get(["x" + str(i) for i in range(80)])
symbols = iter(ctx.gens())


def fresh():
    v = next(symbols)
    g = [next(symbols) for _ in I]
    h = {p: next(symbols) for p in pairs}
    return Jet(v, g, [[h[tuple(sorted((i, j)))] for j in I] for i in I])


V, W = [[fresh() for _ in I] for _ in range(2)]
G, A = fresh(), fresh()
assert next(symbols, None) is None


def z(a):
    return Jet(1, [a, 0, 0], [[a * (a - 1) * (i == j == 0) for j in I] for i in I])


def plus(stream):
    x, y, u = stream
    return x + y + u


def determinant(x, y, z):
    return plus(
        x[i] * (y[(i + 1) % 3] * z[(i + 2) % 3] - y[(i + 2) % 3] * z[(i + 1) % 3])
        for i in I
    )


def bracket(x, y, z):
    return determinant(*[[f.diff(i) for i in I] for f in (x, y, z)])


def f(v):
    return z(-1) * v[0]


def divergence(v):
    return z(2) * plus((z(-2) * v[i]).diff(i) for i in I)


def tree(v, w):
    # Source of the regular closed edge. The first two derivatives suffice.
    return [
        z(2) * plus((z(-2) * G * (v[i] * w[j] - w[i] * v[j])).diff(j) for j in I)
        for i in I
    ]


def disk(v, a):
    # Twice the ordinary disk operator from the two gauge derivatives.
    return -plus(
        G * v[i] * a.diff(i) + z(2) * (z(-2) * G * v[i] * a).diff(i) for i in I
    )


def correction(w, a):
    return z(2) * G * bracket(G, f(w), a)


def opened(v, w):
    return (correction(w, disk(v, A)) - disk(v, correction(w, A))).x


def differential(v, w):
    dG = G * G * divergence(v)
    return (dG * bracket(G, f(w), A) + G * bracket(dG, f(w), A)).x


def hessian(v, a, b, other):
    rows = [G * vi for vi in v]
    x = rows[a]
    if not other:
        return x.h[b]

    # Two derivatives at xi=0 of (1-xi_0) (U^a-xi_a U^0)
    # evaluated at displaced source point xi/(1-xi_0).
    def radial(i):
        return rows[0].d[i] - (i == 0) * rows[0].x

    return [x.h[b][j] - (a == b) * radial(j) - (a == j) * radial(b) for j in I]


def box(other):
    gauge = [2 * G.x * A.d[i] + G.d[i] * A.x for i in I]
    return -sum(
        determinant(hessian(V, i, j, other), hessian(W, j, i, other), gauge)
        for i in I
        for j in I
    )


def digest(f):
    t = f.to_dict()
    # Every term has degree one each in V,W,A and degree three in G.
    for k in t:
        assert [sum(k[i:j]) for i, j in ((0, 30), (30, 60), (60, 70), (70, 80))] == [
            1,
            1,
            3,
            1,
        ]
    return dict(
        terms=len(t),
        l1=sum(abs(int(v)) for v in t.values()),
        sha256=sha256(
            "".join(f"{bytes(k).hex()}:{t[k]}\n" for k in sorted(t)).encode()
        ).hexdigest(),
    )


if __name__ == "__main__":
    scalar = 2 * (differential(V, W) - differential(W, V))
    closed = 2 * correction(tree(V, W), A).x
    opened_pair = opened(V, W) - opened(W, V)
    overlap = box(True) - box(False)
    assert scalar + closed + opened_pair == overlap
    print(
        json.dumps(
            dict(
                scalar=digest(scalar),
                closed=digest(closed),
                opened=digest(opened_pair),
                overlap=digest(overlap),
            ),
            indent=2,
        )
    )
