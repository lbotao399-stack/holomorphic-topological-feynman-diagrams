"""Check the E8 pair's open half-bracket and closed primitive by polarization."""

from functools import cache
from itertools import combinations, permutations, product

import sympy as sp

EYE = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))
FORMS = tuple(combinations(EYE, 2))
GAUGE = tuple(range(6))
THREE = tuple(permutations(range(3)))


def sign(order):
    return (-1) ** sum(i > j for i, j in combinations(order, 2))


def dot(a, b):
    return sum(i * j for i, j in zip(a, b))


@cache
def det(rows):
    return int(sp.Matrix(rows).det(method="domain-ge"))


@cache
def vector(b, d):
    return tuple(det((*b, *d, e)) for e in EYE)


def form(b, x, y):
    return dot(b[0], x) * dot(b[1], y) - dot(b[0], y) * dot(b[1], x)


def identities():
    for a, b, c in product(FORMS, repeat=3):
        for e in EYE:
            assert (
                form(a, vector(b, c), e)
                + form(b, vector(c, a), e)
                + form(c, vector(a, b), e)
            ) == 0
    print("five-dimensional kernel relation", 5 * len(FORMS) ** 3, "entries")
    p = (*EYE, (-1,) * 5)
    for i, j in combinations(GAUGE, 2):
        rest = tuple(r for r in GAUGE if r not in (i, j))
        row = (i, j, *rest)
        assert sign(row) * det(tuple(p[r] for r in (i, j, *rest[1:]))) == -1
    print("closed insertion sign -1 on all 15 pairs")


def polarization(p, b, ratios):
    # The metric is diagonal on the three colours used, each repeated twice.
    # B1 on each pair is 1 and B2 is the corresponding entry of ratios.
    def metric(factor, r, s):
        if r // 2 != s // 2:
            return 0
        return (1, ratios[r // 2])[factor]

    def coefficient(i, word, r):
        s, t = (x for x in word if x != r)
        return (2 * metric(i, s, t) - metric(1 - i, s, t)) * sp.Rational(1, 24)

    def contracted(u, v):
        # Direct polarization of both F4 tensors, summing their common index.
        return sum(
            coefficient(i, u, r) * coefficient(i, v, s) * metric(i, r, s)
            for i, r, s in product((0, 1), u, v)
        )

    value = 0
    for u in combinations(GAUGE, 3):
        v = tuple(i for i in GAUGE if i not in u)
        for m, n in permutations(range(2)):
            dets = det((*b[m], *(p[i] for i in u))) * det((*b[n], *(p[i] for i in v)))
            # Both gradients have a minus. Move the second odd eta over
            # three gauges, then include the positive half-bracket.
            value += (
                sp.Rational(1, 2)
                * sign((m, *(2 + i for i in u), n, *(2 + i for i in v)))
                * dets
                * contracted(u, v)
            )

    d = tuple((p[i], p[i + 1]) for i in (0, 2, 4))
    P = tuple(1 + t for t in ratios)
    R = tuple(1 - t for t in ratios)

    def cubic(labels, u, v):
        return sum(
            sign(o)
            * form(labels[o[0]], vector(labels[o[1]], u), vector(labels[o[2]], v))
            for o in THREE
        )

    # Vary one b into P in the fully polarized cubic, and allocate the
    # other two colour pairs to the two remaining two-form currents.
    variation = sum(
        P[i]
        * (sp.Rational(1, 5) * P[j] * P[k] + 3 * R[j] * R[k])
        * cubic((*b, d[i]), d[j], d[k])
        for i, j, k in THREE
    )
    assert sp.expand(value + variation / 4608) == 0
    return sp.expand(value)


def cartan():
    p = (*EYE, EYE[0])
    q = EYE[1]
    r = tuple(-sum(l) for l in zip(*p, q))
    b = ((q, EYE[2]), (r, EYE[3]))
    assert r == (-2, -2, -1, -1, -1)
    a, beta, c = sp.symbols("a b c")
    value = polarization(p, b, (a, beta, c))
    assert value != 0
    print("three independent Cartan ratios", value)
    t = sp.Symbol("t")
    reduced = sp.rem(value.subs({a: t, beta: t, c: t}), t * t - t + 1, t)
    assert sp.expand(reduced + (2 * t - 1) / 192) == 0
    print("at t^2-t+1=0, half-bracket divided by kappa^2", reduced)
    assert sp.rem(1 - t + t**2, t * t - t + 1, t) == 0
    # Change all six momenta as a second test of the independent ratios.
    p = (
        (-1, -1, 2, -2, -2),
        (-2, -1, 1, 1, -1),
        (2, 0, 2, 1, 2),
        (-1, 0, -1, 2, -2),
        (2, 1, 2, 0, 2),
        (-2, -1, 2, -2, 2),
    )
    q = (2, -1, 1, 0, -1)
    r = tuple(-sum(l) for l in zip(*p, q))
    value = polarization(p, ((q, EYE[1]), (r, EYE[4])), (a, beta, c))
    assert value != 0
    print("second polarization", value)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    identities()
    cartan()
