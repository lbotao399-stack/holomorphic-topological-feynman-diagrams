"""Polarized primary-vector tests at every independent momentum and vector component."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
from argparse import ArgumentParser
import json
import numpy as np

P = ((1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1))
V = ((P[1], P[2]), (P[0], P[2]), (P[0], P[1]), ((1, -1, 0), (0, 1, -1)))
LABELS = tuple(range(4))


def sign(order):
    return (-1) ** sum(a > b for n, a in enumerate(order) for b in order[n + 1 :])


def add(u, v):
    return tuple(x + y for x, y in zip(u, v))


def scale(a, u):
    return tuple(a * x for x in u)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def cross(u, v):
    return tuple(
        u[(i + 1) % 3] * v[(i + 2) % 3] - u[(i + 2) % 3] * v[(i + 1) % 3] for i in range(3)
    )


def det(u, v, w):
    return dot(cross(u, v), w)


def sphere(i, j, vectors):
    u, v = vectors[i], vectors[j]
    # Momentum -p_i-p_j at the third slot. Return its two linear covectors.
    return cross(u, v), scale(-dot(u, P[j]) * dot(v, P[i]), P[i])


def trees(vectors):
    result = Counter()
    for j in (1, 2, 3):
        k, l = sorted(set(LABELS) - {0, j})
        left = sphere(0, j, vectors)
        right = sphere(k, l, vectors)
        for a, b in product(range(2), repeat=2):
            result[a + b] += sign((0, j, k, l)) * det(left[a], right[b], add(P[0], P[j]))
    return tuple(result[n] for n in range(3))


@cache
def corners(order):
    # Every current is affine in the four box lengths on the unit simplex.
    sums = []
    x = (0, 0, 0)
    for i in order:
        x = add(x, P[i])
        sums.append(x)
    return tuple(tuple(add(s, scale(-1, w)) for w in sums) for s in sums)


@cache
def quadrature(n):
    # Choose one length for each linear current and integrate the product.
    idx = list(product(range(4), repeat=n))
    wt = [prod(factorial(v) for v in Counter(seq).values()) for seq in idx]
    den = factorial(n + 3) // 6
    assert sum(wt) == den
    return np.array(idx).T, np.array(wt, dtype=np.int64), den


def disk(order, j, vectors):
    return [-2 * dot(vectors[order[j]], y) for y in corners(order)[j - 1]]


def closed(order, j, vectors):
    # Contract epsilon(u, incoming, outgoing) with epsilon(outgoing,next,y).
    u = vectors[order[j]]
    return np.array(
        [np.outer(y, u) - dot(u, y) * np.eye(3, dtype=np.int64) for y in corners(order)[j]],
        dtype=np.int64,
    )


def boxes(vectors):
    # All matrix entries before multiplication have absolute value at most 12.
    # Include a factor of 3 for each internal closed sum.
    assert 24 * 840 * (3 * 12) ** 4 < 2**62
    n = len(vectors)
    assert n in (2, 4)
    idx, wt, den = quadrature(n)
    opened = shut = 0
    for order in permutations(LABELS):
        slots = [j for j, i in enumerate(order) if i < n]
        factors = [np.array(disk(order, j, vectors))[idx[h]] for h, j in enumerate(slots)]
        assert all(abs(x).max() <= 12 for x in factors)
        terms = prod(factors)
        opened += int(terms @ wt)
        if n == 4:
            matrix = np.eye(3, dtype=np.int64)
            for j in LABELS:
                factor = closed(order, j, vectors)[idx[j]]
                assert abs(factor).max() <= 12
                matrix = matrix @ factor
            shut += int(np.trace(matrix, axis1=1, axis2=2) @ wt)
    # The box stabilizer has order eight. The signed determinant gives 1/6
    # after cancelling its sign against the exterior permutation and Wick sign.
    return F(opened, 48 * den), F(shut, 48 * den)


def mixed():
    cases = []
    for u, v in product(*V[:2]):
        omega = dot(u, P[2]) * dot(v, P[3]) - dot(u, P[3]) * dot(v, P[2])
        # The open sewing has two labelled trees.
        gauge = 0
        for i, j in ((2, 3), (3, 2)):
            gauge += sign((0, i, 1, j)) * 4 * dot(u, P[i]) * dot(v, P[j])
        sph, correction = sphere(0, 1, (u, v))
        diff = add(P[3], scale(-1, P[2]))
        s, t = (det(x, diff, add(P[0], P[1])) for x in (sph, correction))
        box, _ = boxes((u, v))
        assert gauge == -4 * omega and gauge + 2 * s == 0
        assert box == F(-dot(u, P[1]) * dot(v, P[0]), 6)
        assert box - t * F(1, 12) == 0
        cases.append(
            dict(
                vectors=(u, v),
                open_tree=gauge,
                sphere_tree=s,
                gauge_box=str(box),
                correction_tree=t,
            )
        )
    return cases


def gravity():
    cases = []
    for vectors in product(*V):
        ss, st, tt = trees(vectors)
        opened, shut = boxes(vectors)
        assert ss == st == 0
        assert opened == -F(tt, 15) and shut == -F(tt, 120)
        assert 28 * opened + 16 * shut + 2 * tt == 0, (vectors, opened, shut, tt)
        cases.append(
            dict(
                vectors=vectors,
                tree_ss=ss,
                tree_st=st,
                tree_tt=tt,
                gauge_box=str(opened),
                sphere_box=str(shut),
            )
        )
    return cases


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    assert all(dot(p, v) == 0 for p, choices in zip(P, V) for v in choices)
    data = dict(momenta=P, mixed=mixed(), gravity=gravity())
    text = json.dumps(data, indent=2) + "\n"
    path = Path(__file__).with_suffix(".json")
    if args.write:
        path.write_text(text)
    elif text != path.read_text():
        raise ArithmeticError("Transverse contact coefficients changed.")
    print(len(data["mixed"]), len(data["gravity"]))
