"""Even E-string anomaly directly on conserved waves in the ordinary threefold frame."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "subject/physics/m5"))
from heat import MOMENTA, E, bracket, cross, dot, paths, tensor


def sector(waves):
    """Return the bare hyper and tensor four-gons after the common heat factor."""
    det = dot(cross(*MOMENTA[:2]), MOMENTA[2])
    out = [0, 0]
    for order, terms in paths(MOMENTA):
        for momenta4, weight in terms:
            m0, m1, m2, m3 = (tensor(waves[i], q) for i, q in zip(order, momenta4))
            a = m3 * m2 * m1 * m0
            out[0] += weight * int(a[0, 0] + a[1, 1])
            out[1] += weight * int(a[5, 5] - a[2, 2] - a[3, 3] - a[4, 4])
    return tuple(F(str(value)) * F(det, 12 * 8**4) for value in out)


@cache
def classes(waves):
    """Evaluate on a sum of symbols. The hyper has SL(2) and tangent terms."""
    j = [[0] * 3 for _ in E]
    spin = [0] * 3
    gauge = [0] * 3
    for tag, p, v, _ in waves:
        if tag == "X":
            for i, k in product(range(3), repeat=2):
                j[i][k] -= v[i] * p[k]
        if tag == "A":
            spin = [i + k for i, k in zip(spin, v)]
        if tag == "G":
            gauge = [i + k for i, k in zip(gauge, v)]
    s = sum(j[i][i] for i in range(3))
    p = sum(j[i][k] * j[k][i] for i, k in product(range(3), repeat=2))
    c2 = F(s * s - p, 2)
    c3 = dot(cross(*j[:2]), j[2])
    z = c2**2 - 2 * s * c3
    u2 = spin[0] ** 2 + spin[1] * spin[2]
    n = s * s * F(1, 4) - u2
    full = (n**2 - c2 * n + s * c3) / 24
    hyper = (7 * p**2 - 4 * z) / 5760 - p * u2 * F(1, 48) + F(u2**2, 24)
    x = -(gauge[0] ** 2 + gauge[1] * gauge[2])
    first = x + F(s * s - c2, 2)
    # Power coefficients in j-1 for the square of the j-th source.
    return hyper, full - hyper, first**2, 2 * first * n, n**2


def polarized(waves):
    pieces = [
        (
            prod((-1) ** m for m in mask),
            classes(tuple(w for i, w in zip(mask, waves) if i)),
        )
        for mask in product((0, 1), repeat=4)
    ]
    return tuple(sum(sign * piece[j] for sign, piece in pieces) for j in range(5))


def lin(a, u, b, v):
    return tuple(a * i + b * j for i, j in zip(u, v))


@cache
def potential(left, right, k):
    # k=j-1. Use a root sl2 in E8, for which x=-tr_2/2.
    a, p, u, _ = left
    b, q, v, _ = right
    if a != b:
        return (0, 0, 0)
    if a == "X":
        coeff = -F(dot(p, v) * dot(q, u) + (k + 1) * dot(p, u) * dot(q, v), 2)
    else:
        coeff = (2 * u[0] * v[0] + u[1] * v[2] + u[2] * v[1]) * (k if a == "A" else 1)
    return lin(coeff, q, -coeff, p)


def merged(left, right):
    if left[0] != right[0] and "X" not in (left[0], right[0]):
        return None
    a, p, u, _ = left
    b, q, v, _ = right
    tag = b if a == "X" else a
    i = "A" if a == "G" else a
    j = "A" if b == "G" else b
    w = (i, p, u, ())
    z = (j, q, v, ())
    inputs = (z, w) if i == "A" and j == "X" else (w, z)
    ((_, h, y, _),) = bracket(*inputs)
    sign = 1 if inputs == (w, z) else -1
    assert all(not t % 2 for t in y)
    return tag, h, tuple(sign * t // 2 for t in y), ()


def closed(waves, k):
    value = (0, 0, 0)
    for j in range(3):
        w, t, v = waves[j:] + waves[:j]
        p = w[1]
        if w[0] == "X":
            q = lin(1, t[1], 1, v[1])
            u = potential(t, v, k)
            value = lin(1, value, 1, lin(dot(w[2], q), u, dot(w[2], u), p))
        h = merged(w, t)
        if h is not None:
            value = lin(1, value, -1, potential(h, v, k))
    total = tuple(map(sum, zip(*(w[1] for w in waves))))
    return not any(cross(total, value))


def tree(waves, k):
    value = 0
    for sign, i, j, m in ((1, 1, 2, 3), (-1, 2, 1, 3), (1, 3, 1, 2)):
        u = potential(waves[0], waves[i], k)
        v = potential(waves[j], waves[m], k)
        p = lin(1, waves[j][1], 1, waves[m][1])
        value += sign * dot(u, cross(p, v))
    return value


def check():
    def basis(p):
        return [(t, p, x, ()) for t, x in product("XAG", E)]

    triples = 0
    for waves in product(*(basis(p) for p in E)):
        # Degree one in k.
        assert closed(waves, 0) and closed(waves, 1)
        triples += 1
    print("independent wave triples, both source coefficients", triples)
    loops = 0
    rows = 0
    hits = [0] * 5
    for waves in product(*(basis(p) for p in MOMENTA)):
        expected = polarized(waves)
        if all(w[0] != "G" for w in waves):
            loop = sector(waves)
            loops += 1
        else:
            loop = (0, 0)
        assert expected[:2] == loop
        # Degree two in k.
        for k in (0, 1, 2):
            t = tree(waves, k)
            assert t == -2 * (expected[2] + k * expected[3] + k * k * expected[4])
        for i, c in enumerate(expected):
            hits[i] += int(bool(c))
        rows += 1
    print(
        "separated heat wheels", loops, "tree rows", rows, "nonzero components", *hits
    )
    for tags, axes, target in (
        ("GGGG", (0, 0, 0, 0), (-48, 0, 0)),
        ("XXGG", (0, 1, 0, 0), (4, 4, 0)),
        ("XXGG", (1, 0, 0, 0), (4, 0, 0)),
        ("AAGG", (0, 0, 0, 0), (0, -16, 0)),
        ("AAAA", (0, 0, 0, 0), (0, 0, -48)),
    ):
        w = tuple((t, p, E[i], ()) for t, p, i in zip(tags, MOMENTA, axes))
        a, b, c = (tree(w, k) for k in (0, 1, 2))
        coeff = (a, F(4 * b - 3 * a - c, 2), F(c - 2 * b + a, 2))
        assert coeff == target
        print("bare tree coefficients", tags, *axes, "=", *coeff)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
