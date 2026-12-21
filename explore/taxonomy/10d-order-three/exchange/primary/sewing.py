"""Eight-gauge-input type IIB amplitudes in ordered defining traces."""

import sys
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product
from math import factorial, lcm, prod
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / ".htp-root").is_file())
sys.path[:0] = [str(ROOT / "explore/type-i"), str(ROOT / "explore/taxonomy/cs-class")]
from colour import ribbon_theta_gl, standard_sigma
from open_ce import split_minor, trace_tags
from open_theta import (
    SHAPES,
    geometric,
    parity,
    reduce_minor,
    sign_of_wick,
    straight,
    verify_geometry,
)


def clean(row):
    return {k: c for k, c in row.items() if c}


def combine(*rows):
    r = Counter()
    for scale, row in rows:
        for k, c in row.items():
            r[k] += scale * c
    return clean(r)


def relabel(words):
    """Carry the given cyclic words to the consecutive trace coefficient."""
    target = trace_tags(tuple(sorted(map(len, words))))
    for order in permutations(target):
        if any(len(x) != len(y) for x, y in zip(words, order)):
            continue
        for rotations in product(*(range(len(t)) for t in order)):
            s = [None] * 8
            for w, t, j in zip(words, order, rotations):
                for src, dst in zip(w, t[j:] + t[:j]):
                    s[src] = dst
            yield tuple(s), parity(s)


def alternate(group, graph):
    """Apply the signed relabelling sum to products of two five-minors."""
    denominator = lcm(*(F(v).denominator for v in graph.values()))
    ints = [(a, b, int(c * denominator)) for (a, b), c in graph.items() if c]
    out = {}
    for shape, maps in group.items():
        raw = Counter()
        for perm, mul in maps.items():
            if not mul:
                continue
            for a, b, c in ints:
                m = mul * c
                for left, u in reduce_minor(tuple(perm[k] for k in a)):
                    for right, v in reduce_minor(tuple(perm[k] for k in b)):
                        raw[tuple(sorted((left, right)))] += m * u * v
        r = Counter()
        for (left, right), value in raw.items():
            if value:
                for mon, sign in straight(left, right):
                    r[shape, mon] += value * sign
        out.update((k, F(v, denominator)) for k, v in r.items() if v)
    return out


def groupof(terms):
    groups = defaultdict(Counter)
    for words, t in terms:
        shape = tuple(sorted(map(len, words)))
        for perm, sign in relabel(words):
            groups[shape][perm] += t * sign
    return groups


@cache
def theta(shape):
    sign = standard_sigma(shape)
    assert sign == sign_of_wick(shape)
    aut = 2 * prod(factorial(shape.count(x)) for x in set(shape))
    colors = groupof(
        (tuple(tuple(i - 1 for i in w) for w in words), sign * c[0])
        for words, c in ribbon_theta_gl(shape).items()
        if 0 in c
    )
    return {k: v / aut for k, v in alternate(colors, geometric(shape)).items()}


def chain(a):
    """Propagate a product through four ordinary open vertices."""
    words = {tuple(range(a)): 1}
    for j in range(a, a + 4):
        new = {}
        for w, c in words.items():
            new[(j,) + w] = c
            new[w + (j,)] = -c
        words = new
    return [((w + tuple(range(a + 4, 8)),), c) for w, c in words.items()]


@cache
def wheel(a):
    """One closed edge, a left and 4-a right gauge spectators."""
    assert a in (1, 2, 3)
    b = 4 - a
    left = tuple(range(a))
    mid = tuple(range(a, a + 4))
    right = tuple(range(a + 4, 8))
    slots = [*left, 8]
    for i, j in enumerate(mid):
        slots.extend([j, 9 + 2 * i, 10 + 2 * i])
    slots.extend([*right, 17])
    assert sorted(slots) == list(range(18))
    flag = parity(slots)
    bracket = (-1) ** a
    assert flag * bracket == 1
    symmetry = factorial(a) * factorial(b) * (2 if a == b else 1)
    graph = {
        ((i,) + mid, left + (j,) + right): F(4 - k, 6 * 120 * symmetry)
        for i in left
        for k, j in enumerate(mid)
    }
    return alternate(groupof(chain(a)), graph)


def boundary(lengths, first, second):
    """Q0 c = -c² on an alternating seven-letter symbol."""
    terms = []
    for v in range(7):
        words = tuple(
            tuple(
                k
                for i in w
                for k in ((i,) if i < v else (i, i + 1) if i == v else (i + 1,))
            )
            for w in trace_tags(lengths)
        )
        graph = Counter(product(split_minor(first, v), split_minor(second, v)))
        terms.append(((-1) ** (v + 1), alternate(groupof([(words, 1)]), graph)))
    return combine(*terms)


def openbasis(positive):
    minors = list(combinations(range(7 if positive else 6), 5))
    for a, b in combinations_with_replacement(minors, 2):
        if not positive or len(set(a + b)) == 7:
            yield ((7,), a, b), boundary((7,), a, b)


def select(col, t):
    return {k: v for k, v in col.items() if len(k[0]) == t}


def solve(pairs, target):
    labels, cols = zip(*pairs)
    keys = sorted(set(target).union(*(set(d) for d in cols)))
    M = sp.Matrix([[c.get(k, 0) for c in cols] for k in keys])
    B = sp.Matrix([target.get(k, 0) for k in keys])
    _, ids = M.rref()
    part = M[:, list(ids)]
    _, rows = part.T.rref()
    x = part[list(rows), :].inv() * B[list(rows), :]
    res = B - part * x
    assert not any(res)
    return len(ids), {labels[i]: F(z) for i, z in zip(ids, x) if z}


# Consecutive trace lengths, then the ordered five-minors. The signs
# are for preimages of the contacts, so reverse them in the action.
PREIMAGES = {
    ("7", "01234", "01256"): F(-347, 103680),
    ("7", "01234", "01356"): F(-107, 69120),
    ("223", "01245", "02346"): F(-1, 10368),
}


def unpack(row):
    return tuple(tuple(map(int, col)) for col in row)


def singleton(target, lengths):
    """Recover a lift with exactly one derivative on the first singleton."""
    g = groupof([(tuple(trace_tags(lengths)), 1)])
    pairs = []
    for a, b in combinations_with_replacement(combinations(range(8), 5), 2):
        if len(set(a + b)) == 8 and 0 not in b:
            pairs.append(((a, b), alternate(g, {(a, b): 1})))
    pairs.sort(key=lambda pair: len(pair[1]))
    rank, coeffs = solve(pairs, {k: v for k, v in target.items() if k[0] == lengths})
    assert rank == {(1, 1, 6): 4, (1, 2, 5): 6, (1, 3, 4): 4}[lengths]
    print("closed lift", lengths, "rank", rank, "from", len(pairs))
    data = dict(pairs)
    for (a, b), c in coeffs.items():
        print("  ", "".join(map(str, a)), "".join(map(str, b)), c)
        assert a[0] == 0 and 0 not in b
    return combine(*[(c, data[key]) for key, c in coeffs.items()]), len(coeffs)


def check():
    verify_geometry()
    bare = combine(*[(1, theta(s)) for s in SHAPES])
    m24, m33 = wheel(1), wheel(2)
    assert m24 == wheel(3)
    print("bare monomials", sorted(Counter(k[0] for k in bare).items()))
    print("mixed monomials", len(m24), len(m33))
    s = select(bare, 1)
    for pos in (True, False):
        cols = list(openbasis(pos))
        rank, coeffs = solve(cols, combine((1, s), (1, m24), (1, m33)))
        extended, weights = solve([*cols, ("2+4", m24), ("3+3", m33)], s)
        assert (len(cols), rank) == ((105, 2) if pos else (21, 3))
        assert extended == rank + 2
        assert weights == {**coeffs, "2+4": -1, "3+3": -1}
        if pos:
            assert coeffs == {unpack(k): v for k, v in PREIMAGES.items() if k[0] == "7"}
        print(
            "positive" if pos else "general",
            len(cols),
            "ranks",
            rank,
            extended,
            "mixed coefficients",
            -weights["2+4"],
            -weights["3+3"],
        )
    opened = []
    for key, c in PREIMAGES.items():
        print("open primitive", *key, c)
        opened.append((c, boundary(*unpack(key))))
    closed = [singleton(bare, L) for L in ((1, 1, 6), (1, 2, 5), (1, 3, 4))]
    assert sum(count for _, count in closed) == 10
    res = combine(
        (1, bare),
        (1, m24),
        (1, m33),
        *[(-c, row) for c, row in opened],
        *[(-1, row) for row, _ in closed],
    )
    assert not res
    print("all trace and momentum coefficients cancel")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check()
