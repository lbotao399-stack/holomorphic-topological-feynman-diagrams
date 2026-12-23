"""Planar elimination on the two end weights of the supported puncture."""

from itertools import combinations
from math import prod
from random import Random


def bracket(p, q):
    return p[0] * q[1] - p[1] * q[0]


def columns(weight):
    deg = weight + 5
    assert deg % 2 == 0
    return tuple(
        ((deg - 6 - 3 * b - 4 * c) // 2, b, c)
        for c in range((deg - 6) // 4 + 1)
        for b in range((deg - 6 - 4 * c) // 3 + 1)
        if (deg - 6 - 3 * b - 4 * c) % 2 == 0
    )


def evaluate(points, columns):
    z = []
    for i in range(4):
        p, q, r = points[:i] + points[i + 1 :]
        z.append((-1) ** i * (bracket(p, q) + bracket(q, r) + bracket(r, p)))
    assert sum(z) == 0
    disc = prod(u - v for u, v in combinations(z, 2))
    e2, e3, e4 = [sum(map(prod, combinations(z, a))) for a in range(2, 5)]
    return [disc * e2**a * e3**b * e4**c for a, b, c in columns]


def differential(points, columns):
    out = [0] * len(columns)
    for i, j in combinations(range(5), 2):
        p, q = points[i], points[j]
        y = [(p[0] + q[0], p[1] + q[1])]
        y += [v for k, v in enumerate(points) if k not in (i, j)]
        yval = evaluate(y, columns)
        for k, v in enumerate(yval):
            out[k] += (-1) ** (i + j) * bracket(p, q) * v
    return out


def modular_rank(rows, prime):
    pivots = {}
    for row in rows:
        v = [a % prime for a in row]
        for i, x in enumerate(v):
            if not x:
                continue
            if i not in pivots:
                pivots[i] = [a * pow(x, -1, prime) % prime for a in v]
                break
            for j, a in enumerate(pivots[i]):
                v[j] = (v[j] - x * a) % prime
    return len(pivots)


def check_small():
    rng = Random(23043)
    cols = columns(23)
    vals = []
    for _ in range(64):
        pts = [(rng.randrange(-10, 11), rng.randrange(-10, 11)) for _ in range(4)]
        pts.append(tuple(-sum(coord) for coord in zip(*pts)))
        vals.append(differential(pts, cols))
    r = modular_rank(vals, 1009)
    print("T=23 unrestricted alternating degree 28", len(cols), "rank", r)
    assert r == len(cols) - 1
    print("trilinear image", 4 * 2**27 - 3**27 - 5)


def check_large():
    costs = [j - 1 for j in range(12) for _ in range(j + 2)]
    assert sum(costs[:32]) == 83 and sum(costs[:33]) == 88
    print("T=43 minimal weight at 32,33:", sum(costs[:32]), sum(costs[:33]))
    pairing = [36 - 13 * i for i in range(7)]
    assert all(pairing)
    print("orders 5 and 6 anti-diagonal", pairing)
    for c in (10, 15):
        cap2 = 2 * 13 * c + sum(
            (j + 2) * max(0, 5 * (j - 1) + c * (3 - j)) for j in range(12)
        )
        print("P +", c, "d bound", cap2 // 2)


if __name__ == "__main__":
    check_small()
    check_large()
