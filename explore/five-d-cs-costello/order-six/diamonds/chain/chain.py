"""Square chains with two terminal diamonds. Parameter s is the number of squares.

word(s, [(e,(a,b,c)), ...]) inserts scalar edge currents in that order,
with source values (a,b,c,-a-b-c) for each insertion independently.
Results omit the common bracket power and use pi^(s+1+2j) in slot j.
"""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, prod
from numbers import Rational
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "k4"))
from period import period

HALF = Q(1, 2)


def multiple(a, v):
    return tuple(a * x for x in v)


def plus(u, v):
    assert len(u) == len(v)
    return tuple(a + b for a, b in zip(u, v))


def convolution(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, x in enumerate(p):
        for j, y in enumerate(q):
            r[i + j] += x * y
    return tuple(r)


def prefactor(s):
    return Q(prod(range(1, 2 * s + 2, 2)), 2 ** (s + 1))


@cache
def gamma(x):
    """Gamma with sqrt(pi) removed at a half-integer."""
    assert x > 0 and x.denominator in (1, 2)
    return Q(1) if x <= 1 else (x - 1) * gamma(x - 1)


def merge(row):
    return prod(map(gamma, row)) / gamma(sum(row))


@cache
def center(q, t):
    """Six indices for the left center, or three for the right."""
    if len(t) == 3:
        return sum(t), merge(t)
    a, b = t[1], sum(t[2:5])
    h = a + b - q
    assert 0 < a < q and 0 < b < q and 0 < h < q
    R = (t[0], h, t[5])
    return sum(R), merge(t[2:5]) * merge((q - a, q - b)) * merge(R)


@cache
def square(q, exponent, left, right, extra):
    """Sum the signed determinant power on one completed square."""
    result = (0, 0)
    for j in range(exponent + 1):
        a, b = exponent - j + 1, j + 1
        outer = plus((a, b, b, a), extra)
        result = plus(result, multiple((-1) ** j * comb(exponent, j), period((left, *outer, right), q)))
    return result


@cache
def seam(q, left, right, a, b):
    assert a + b + q == left + right
    return gamma(a) * gamma(b) * gamma(q) / (gamma(left) * gamma(right))


def positive(s, kind):
    """Bare, or the positive transverse moment for D or W_s."""
    assert s >= 2 and kind in ("bare", "direct", "right")
    e = s + (kind != "bare")
    q = e + 7 * HALF
    t = [1] * 9
    t[1] = s + 1 + (kind == "right")
    t[3] = s + 1 + (kind == "right")
    t[7] = s + 1 + (kind == "direct")
    if kind == "direct":
        # Insert the path total after doing its internal simplex.
        t[3] += 1
        multiplier = Q(s + 3, s + 1)
    else:
        multiplier = 1
    left, a = center(q, tuple(t[:6]))
    right, b = center(q, tuple(t[6:]))
    answer = (prefactor(s) * multiplier * a * b,)
    for i in range(1, s + 1):
        end = 3 + i + (kind == "direct")
        answer = convolution(answer, square(q, e, left, end, (0, 0, 0, 0)))
        if i < s:
            left = q + 2 - end
            answer = multiple(seam(q, end, left, 1, 1), answer)
        else:
            assert end == right
    return answer


def first(s):
    """Bare and all first edge moments in the basis P, (p0-p1)/2, (p2-p3)/2."""
    zero = (0,) * (s + 1)
    if s % 2:
        k = zero
        d = multiple(-1, positive(s, "direct"))
        D = (zero, zero, d)
        W = (zero, zero, multiple(Q(6, 5), d))
        V = (zero, multiple(-1, positive(s, "right")), zero)
    else:
        k = positive(s, "bare")
        x = Q(s + 1, s + 3) / (s + 7 * HALF)
        D = (zero, multiple(5 * HALF * x, k), zero)
        W = (multiple(-HALF, k), multiple(-(s + HALF) * x, k), zero)
        V = (multiple(HALF, k), zero, multiple(-(s + 1) / (s + 7 * HALF), k))

    def add(v, w):
        return tuple(plus(a, b) for a, b in zip(v, w))

    def scale(c, v):
        return tuple(multiple(c, x) for x in v)

    P = (k, zero, zero)
    p0 = (multiple(HALF, k), k, zero)
    p2 = (multiple(-HALF, k), zero, k)
    through = add(W, scale(-1, D))
    rows = [
        W,
        D,
        through,
        add(through, p0),
        add(through, P),
        add(W, P),
        V,
        add(V, p2),
        add(V, scale(-1, P)),
    ]
    for i in range(1, s + 1):
        w = W if i == 1 else V if i == s else scale(-HALF, P)
        y = scale(-HALF if i == s else HALF, P)
        rows.extend([scale(-HALF, w)] * 2 + [add(y, scale(HALF, w))] * 2)
    rows.extend([scale(HALF, P)] * (2 * s - 2))
    assert len(rows) == 6 * s + 7
    return k, tuple(rows)


# Local node numbers 0,1 are the incoming pair, 2,3 the outgoing pair.
# The final square is traversed backwards, preserving original edge orientations.
PARTS = {
    "left": ((2, 4), (4, 5), (4, 6), (6, 7), (7, 5), (5, 3)),
    "right": ((0, 6), (6, 7), (7, 1)),
    "square": ((0, 2), (0, 3), (1, 2), (1, 3)),
    "last": ((2, 0), (2, 1), (3, 0), (3, 1)),
    "links": ((0, 2), (1, 3)),
}


def parts(s):
    """Yield kind, square index, global edge numbers and directed endpoints."""
    a, b, c, d = ([4 * i + j for i in range(s)] for j in range(4))
    l, r, x, y, z, h = range(4 * s, 4 * s + 6)

    def segment(name, i, start, label):
        edges = tuple((label[u], label[v]) for u, v in PARTS[name])
        return name, i, tuple(range(start, start + len(edges))), edges

    yield segment("left", 0, 0, (None, None, a[0], b[0], l, r, x, y))
    for i in range(1, s + 1):
        tail = (a[i - 1], b[i - 1], c[i - 1], d[i - 1])
        yield segment(
            "square" if i < s else "last", i, 9 + 4 * (i - 1), tail if i < s else tail[2:] + tail[:2]
        )
        if i < s:
            head = (a[i], b[i]) if i + 1 < s else (c[i], d[i])
            yield segment("links", i, 9 + 4 * s + 2 * (i - 1), tail[2:] + head)
    yield segment("right", s, 6, (a[-1], b[-1], None, None, None, None, z, h))


def edges(s):
    answer = [None] * (6 * s + 7)
    for _, _, slots, row in parts(s):
        for i, e in zip(slots, row):
            answer[i] = e
    return tuple(answer)


# Source coefficients in the independent p0,p1,p2 basis.
ZERO = (0, 0, 0)
A, B, C = (1, 0, 0), (0, 1, 0), (0, 0, 1)
P = plus(A, B)
SUPPLY = (A, B, C, (-1, -1, -1))
FLOWS = sorted({tuple(sum(x) for x in zip(*row)) for row in product(*[(ZERO, v) for v in SUPPLY])})


def component(edges, v):
    nodes = {v}
    while True:
        more = nodes | {j for e in edges if nodes.intersection(e) for j in e}
        if nodes == more:
            return nodes
        nodes = more


def summed(vertices, demand):
    return tuple(sum(demand[v][i] for v in vertices) for i in range(3))


@cache
def step(kind, state):
    """Enumerate one forest on the current part with its unique local currents."""
    edges = PARTS[kind]
    vertices = {i for e in edges for i in e}
    active = [] if state is None or not state[0] else [(0, 1)]
    answers = []
    for omit in product((0, 1), repeat=len(edges)):
        forest = [e for e, skip in zip(edges, omit) if not skip]
        # Reject cycles, including a path closing through the old frontier.
        with_old = active + forest
        if any(v in component(with_old[:j], u) for j, (u, v) in enumerate(with_old)):
            continue
        if kind == "right":
            if component(with_old, 0) != vertices:
                continue
            outputs = [None]
        else:
            joined = component(with_old, 2)
            if joined | component(with_old, 3) != vertices:
                continue
            outputs = [(3 in joined, y) for y in FLOWS]
        groups = {frozenset(component(forest, v)) for v in vertices}
        cuts = [component([f for f in forest if f != e], e[0]) if e in forest else set() for e in edges]
        for out in outputs:
            demand = {}
            if state is not None:
                demand[0] = state[1]
                demand[1] = plus(P, multiple(-1, state[1]))
            if out is not None:
                demand[2] = multiple(-1, out[1])
                demand[3] = plus(out[1], multiple(-1, P))
            if kind == "left":
                demand.update({4: ZERO, 5: ZERO, 6: A, 7: B})
            if kind == "right":
                demand.update({6: C, 7: SUPPLY[3]})
            if any(summed(g, demand) != ZERO for g in groups):
                continue
            current = tuple(summed(cut, demand) for cut in cuts)
            answers.append((out, omit, current))
    return tuple(answers)


def count(state):
    return sum(x[0] for x in state)


@cache
def weight(kind, s, k, i, old, new, extra):
    q = s + 7 * HALF + k
    if kind in ("left", "right"):
        power, factor = center(q, tuple(1 + x + s * int(j in (1, 3)) for j, x in enumerate(extra)))
        assert power == (q - 1 - new if kind == "left" else 3 + s + old)
        return (factor,)
    if kind == "links":
        return (seam(q, i + 3 + old, q - i - 1 - new, extra[0] + 1, extra[1] + 1),)
    if kind == "last":
        extra = (extra[0], extra[2], extra[1], extra[3])
    return square(q, s, q - i - old, 3 + i + new, extra)


def word(s, letters):
    """Return all s+1 coefficients for one finite current word, with repeated edges allowed."""
    assert isinstance(s, int) and s >= 2
    letters = tuple(letters)
    for e, v in letters:
        assert (
            isinstance(e, int)
            and 0 <= e < 6 * s + 7
            and len(v) == 3
            and all(isinstance(x, Rational) for x in v)
        )
    k = len(letters)
    data = {(None,) * k: (prefactor(s),)}
    width = 1
    for kind, i, slots, _ in parts(s):
        next_data = {}
        width += kind in ("square", "last")
        local = [(j, slots.index(e), v) for j, (e, v) in enumerate(letters) if e in slots]
        for state, values in data.items():
            old = 0 if kind == "left" else count(state)
            for row in product(*(step(kind, x) for x in state)):
                coeff = prod(sum(x * y for x, y in zip(row[j][2][e], v)) for j, e, v in local)
                if not coeff:
                    continue
                dest = tuple(t[0] for t in row)
                extra = tuple(sum(t[1][j] for t in row) for j in range(len(slots)))
                new = 0 if kind == "right" else count(dest)
                local_value = weight(kind, s, k, i, old, new, extra)
                if any(local_value):
                    val = multiple(coeff, convolution(values, local_value))
                    next_data[dest] = plus(next_data.get(dest, (0,) * width), val)
        data = next_data
    return data.get((None,) * k, (0,) * (s + 1))
