"""The two conserved probes of the level-two adjoint top disk."""

import sys
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent.parent)]
import open_theta as ot
from characters import dimension


def parity(row):
    return (-1) ** sum(i > j for i, j in combinations(row, 2))


# Wave labels are ordered by coordinate, then colour.  The first two
# triples on the second probe instead share a two-dimensional plane.
TRIPLE = (1, 1, -2)
PLANE = ((0, 0), (1, -1), (1, 1), (-1, 0), (1, -3), (-2, 3))
PERMS = [(p, parity(p)) for p in permutations(range(3))]


@cache
def three(rows):
    """Polynomial for a coordinate occupied by three waves.

    Each (h,mask) specifies a symmetric colour row and the determinants
    that use this slot. Nine exponents, each at most five, use base eight.
    """
    out = Counter()
    for perm, sign in PERMS:
        word = 0
        for (h, mask), j in zip(rows, perm, strict=True):
            word += 8 ** (3 * h + j)
            sign *= TRIPLE[j] ** mask.bit_count()
        out[word] += sign
    return {k: v for k, v in out.items() if v}


@cache
def six(rows):
    """All 6! actual labelings on the two-coordinate plane."""
    labels = [
        tuple(i for i, (_, mask) in enumerate(rows) if mask & bit) for bit in (1, 2, 4)
    ]
    assert all(len(x) == 2 for x in labels)
    out = Counter()
    for p in permutations(range(6)):
        factor = parity(p)
        for i, j in labels:
            a, b = PLANE[p[i]]
            c, d = PLANE[p[j]]
            factor *= a * d - b * c
        if factor:
            word = sum(8 ** (3 * h + p[i] % 3) for i, (h, _) in enumerate(rows))
            out[word] += factor
    return {k: v for k, v in out.items() if v}


def crosses(m, n):
    """One crossing of odd waves and one per shared determinant."""
    return 1 + (m & n).bit_count()


@cache
def assignments(rows, width):
    # Pull exactly three or six rows forward for the first block of axes.
    out = Counter()
    for ids in combinations(range(len(rows)), 3 * width):
        head = tuple(rows[i] for i in ids)
        if any(sum(bool(x & b) for _, x in head) != width for b in (1, 2, 4)):
            continue
        tail = tuple(x for i, x in enumerate(rows) if i not in ids)
        sign = (-1) ** sum(
            crosses(rows[j][1], rows[i][1])
            for i in ids
            for j in range(i)
            if j not in ids
        )
        out[head, tail] += sign
    return [(h, t, s) for (h, t), s in out.items() if s]


@cache
def polynomial(rows, width=1):
    if not rows:
        return {0: 1}
    out = Counter()
    for head, tail, sign in assignments(rows, width):
        a = three(head) if width == 1 else six(head)
        if not a:
            continue
        b = polynomial(tail)
        for i, v in a.items():
            for j, w in b.items():
                out[i + j] += sign * v * w
    return {k: v for k, v in out.items() if v}


def colour_projection():
    # Each colour row is symmetrized with denominator 5!.
    power = {0: 1}
    det = three(((0, 0), (1, 0), (2, 0)))
    for _ in range(5):
        step = Counter()
        for i, v in power.items():
            for j, w in det.items():
                step[i + j] += v * w
        power = step
    return {
        i: v * prod(factorial((i >> (3 * j)) % 8) for j in range(9))
        for i, v in power.items()
        if v
    }


PROJECTOR = colour_projection()


@cache
def evaluate(rows):
    def value(width):
        d = polynomial(rows, width)
        return F(sum(v * PROJECTOR.get(k, 0) for k, v in d.items()), factorial(5) ** 3)

    return value(1), value(2)


def test(colours, row0, row1, row2):
    assert all(colours.count(i) == 5 for i in range(3))
    rows = (row0, row1, row2)
    if any(len(set(row)) != 5 for row in rows):
        return 0, 0
    labels = [
        (colours[i], sum(1 << j for j in range(3) if i in rows[j])) for i in range(15)
    ]
    # Interchanging equal labels with even derivative count kills the term.
    if any(labels.count(x) > 1 and x[1].bit_count() % 2 == 0 for x in labels):
        return 0, 0
    sign = prod(parity(row) for row in rows)
    sign *= (-1) ** sum(
        crosses(x[1], y[1]) for x, y in combinations(labels, 2) if x > y
    )
    a, b = evaluate(tuple(sorted(labels)))
    return sign * a, sign * b


def sum_values(entries):
    a = b = 0
    for mult, (x, y) in entries:
        a += mult * x
        b += mult * y
    return a, b


def wheel():
    colours = (0,) * 5 + (1,) * 5 + (2,) * 5
    path = list(range(5))
    x = list(range(5, 10))
    y = list(range(10, 15))
    yield 1, test(colours, path, x, y)
    for j in range(5):
        # Edge 5 leaves the root.  The arriving wave has coefficients
        # t_5+t_0+...+t_{j-1}. The other is its complementary sum.
        left = {5, *range(j)}
        yield -5 * F(len(left), 6), test(colours, path, [j, *x[1:]], y)
        yield -5 * F(6 - len(left), 6), test(colours, path, x, [j, *y[1:]])
        for k in range(5):
            right = set(range(k, 5))
            mean = F(len(left) * len(right) + len(left & right), 42)
            yield 25 * mean, test(colours, path, [j, *x[1:]], [k, *y[1:]])


def root_signs():
    # Marked-end internal labels 15,16,17 are in arm order. The first
    # and third arms span the two independent adjoint actions.
    alpha = ((1, 0), (-1, -1), (0, 1))
    value = [[0, 0] for _ in range(3)]
    for i, j, k in permutations(range(3)):
        a, b = alpha[i]
        c, d = alpha[j]
        for t in range(6):
            # The linear hit is on the spectator (0) or a derivative (1..5).
            tensor = [10, 11, 12, 13, 14]
            tensor.insert(t, 15 + k)
            tensor.extend([8, 15 + i, 9, 15 + j])
            sign = parity(tensor) * ((-1) ** (t - 1) if t else 1)
            # Swap the last two arms of the alternating cubic to compare
            # with the colour defined with the first two arms occupied.
            value[k][int(t != 0)] -= sign * (a * d - b * c)
    assert value == [[2, -10]] * 3
    return value


def theta(shape):
    graph = ot.theta(shape)
    a, b, c = ([u - 1 for u in graph.interior[key]] for key in "ABC")
    weights = [ot.twoloop.mu_weights(graph)[i + 1] for i in range(8)]
    for p in combinations(b, 4 - len(a)):
        upper = a + list(p)
        lower = [i for i in b if i not in p] + c
        sign = parity([0] + [2 + i for i in upper] + [1] + [2 + i for i in lower])
        for q in combinations(b, 4 - len(a)):
            # The common sign (-1)^len(b) is included in the graph sum.
            colours = tuple(1 if i in a or i in q else 2 for i in range(8))
            colours += (1, 2) + (0,) * 5
            for i in lower:
                for j in upper:
                    v = sign * weights[i] * weights[j]
                    # The root factor two is included in the graph sum.
                    for r, k in [(10, 8), (8, 5), (9, 5)]:
                        yield (
                            v * k,
                            test(
                                colours, [r, 11, 12, 13, 14], [i, *upper], [j, *lower]
                            ),
                        )


def graphs():
    total = []
    for shape in ot.SHAPES:
        g = ot.theta(shape)
        geometric = (
            ot.twoloop.c0(shape, 5) * ot.twoloop.sgn_detBC(10, g.edges, 9, g.C3()) ** 5
        )
        wick = ot.sign_of_wick(shape)
        middle = (-1) ** (shape[1] - 1)
        symmetry = prod(factorial(n) for n in Counter(shape).values())
        pair = sum_values(theta(shape))
        row = F(2, 86400 * symmetry) * geometric * wick * middle
        total.append((row, pair))
        print(
            "theta",
            shape,
            "heat",
            geometric,
            "Wick",
            wick,
            "middle",
            middle,
            "symmetry",
            symmetry,
            "probes",
            *pair,
        )
    return sum_values(total)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert sum(TRIPLE) == 0 and all(sum(v) == 0 for v in zip(*PLANE, strict=True))
    ce = [dimension(j, geometry=lambda p: 1) for j in range(14)]
    assert ce == [1, 0, 0, 1] + [0] * 10
    print("one-factor invariant exterior powers 0 to 13", *ce)
    print("marked endpoint (spectator, derivatives)", root_signs())
    a, b = sum_values(wheel())
    print("wheel", a, b, "combined", a + 536 * b)
    assert (a, b) == (-38900736000, 72576000)
    assert a + 536 * b == 0
    x, y = graphs()
    print("theta sum", x, y, "combined", x + 536 * y)
    assert (x, y) == (F(35, 3), F(7, 24))
    assert x + 536 * y == 168
