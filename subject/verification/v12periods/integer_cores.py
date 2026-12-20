"""Integral three-point sharpness from convergent position identities."""

import sys
from fractions import Fraction as F
from itertools import combinations, permutations
from math import prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "evaluator/review3/bulk"))

from controls import det_inverse, loops
from radial import gamma, wheel

K5 = tuple(combinations(range(5), 2))
K33 = tuple((i, j) for i in range(3) for j in range(3, 6))
PRISM = ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5))


def converges(edges, q, powers):
    n = len(edges)
    assert len(powers) == n and sum(powers) == q * loops(edges, range(n))
    return all(
        sum(powers[j] for j in s) > q * loops(edges, s)
        for k in range(1, n)
        for s in combinations(range(n), k)
    )


def digits(s):
    return tuple(map(int, s))


def vector(result):
    assert set(result) <= {0, 3, 5}
    return tuple(result.get(j, F()) for j in (0, 3, 5))


def linear(*pairs):
    return tuple(sum(c * v[i] for c, v in pairs) for i in range(3))


def rep(w):
    # Two star centres, three terminals, terminal edges indexed by their endpoints.
    edges = tuple(combinations(range(3), 2))
    return min(
        tuple(w[b + i] for b in (s, 3 - s) for i in p)
        + tuple(w[6 + edges.index(tuple(sorted((p[i], p[j]))))] for i, j in edges)
        for p in permutations(range(3))
        for s in (0, 3)
    )


def contraction(w):
    assert w.count(0) == 1 and w.index(0) >= 6
    # Dual position graph K5 minus two disjoint edges. The remaining terminal is the hub.
    i, j = tuple(combinations(range(3), 2))[w.index(0) - 6]
    k = 3 - i - j
    hub = (w[k], w[6 + 2 - j], w[k + 3], w[6 + 2 - i])
    rim = (w[i], w[3 + i], w[3 + j], w[j])
    v = wheel(3, [3 - a for a in hub], [3 - a for a in rim])
    return vector(v)


def prism():
    # Integrate divergence at the first star of powers 2,1,1.
    reps = sorted(
        {
            rep(w)
            for s in combinations(range(9), 3)
            if converges(PRISM, 3, w := tuple(1 + (j in s) for j in range(9)))
        }
    )
    assert len(reps) == 6
    coefficients = []
    constants = []
    for raw in (
        "211211121",
        "211211112",
        "211112121",
        "211112211",
        "211212111",
        "211122111",
    ):
        w = digits(raw)
        assert w[:3] == (2, 1, 1) and converges(PRISM, 3, w)
        row = [0] * len(reps)
        rhs = vector({})
        for i in (1, 2):
            for decrease, z in ((0, 1), (5 + i, -1)):
                x = list(w)
                x[i] += 1
                x[decrease] -= 1
                if min(x):
                    assert converges(PRISM, 3, x)
                    row[reps.index(rep(x))] += z
                else:
                    rhs = linear((1, rhs), (-z, contraction(x)))
        coefficients.append(row)
        constants.append(rhs)
    determinant, inverse = det_inverse(coefficients)
    assert determinant
    print("prism equations determinant", determinant)
    result = {}
    for w, row in zip(reps, inverse, strict=True):
        v = linear(*zip(row, constants, strict=True))
        result[w] = v
        print("prism", "".join(map(str, w)), *(str(u) for u in v))
    assert det_inverse(list(result.values())[:3])[0] == F(5, 36)
    return result


def boundary(graph, i, base):
    # Exact t_i integration with b_i=0. Domain check via all subsets of G/i.
    a, b = graph[i]
    edges = [tuple(a if t == b else t for t in edge) for edge in graph]
    assert base[i] == 0 and converges(
        edges[:i] + edges[i + 1 :], 3, base[:i] + base[i + 1 :]
    )
    terms = 0
    for tree in combinations(
        set(range(len(graph))) - {i}, max(max(edge) for edge in graph)
    ):
        if loops(graph, tree):
            continue
        higher = tuple(u + (j not in tree) for j, u in enumerate(base))
        assert converges(graph, 4, higher)
        terms += 1
    return terms


def sharpness(rows):
    # The first K33 star has three equal position weights 2.
    bip = []
    for raw in ("111112122", "111112221"):
        w = digits(raw)
        assert converges(K33, 3, w)
        z = tuple(3 - a for a in w[3:]) + (1, 1, 1)
        v = rows[rep(z)]
        print("K33", raw, *(str(u) for u in v))
        bip.append(v)
    # 03 contracted to hub. Rim order 1,4,2,5.
    for s in combinations(range(8), 4):
        powers = tuple(1 + (j in s) for j in range(8))
        try:
            row = vector(wheel(3, powers[:4], powers[4:]))
        except AssertionError:
            continue
        if row[0]:
            break
    else:
        raise AssertionError
    b = tuple((0,) + tuple(powers[j] for j in (1, 3, 0, 4, 7, 2, 5, 6)))
    terms = boundary(K33, 0, b)
    det = det_inverse([*bip, row])[0]
    print("K33 boundary", b, "terms", terms, "row", *map(str, row), "det", det)
    assert det
    # K5, q=3. Complete the position graph and send vertex 1 to infinity.
    w = digits("1122222222")
    assert converges(K5, 3, w)
    v = rows[rep(digits("211122111"))]
    assert v == (0, F(5, 3), -F(5, 3))
    print("K5 adjacent units", *map(str, v))
    # K5/01 at q=3. Three pairs of powers 2,2 merge into spokes of power 1.
    terms = boundary(K5, 0, (0,) + (2,) * 9)
    rat = vector(wheel(3, [1] * 3, [2] * 3))
    assert rat == (F(1, 2), 0, 0)
    # K5, q=4. Infinity at 4. Position star at 5 has legs only to 2 and 3.
    w = digits("1223322333")
    assert converges(K5, 4, w)
    beta = {edge: 4 - u for edge, u in zip(K5, w, strict=True)}
    extra = [8 - sum(t for edge, t in beta.items() if i in edge) for i in range(5)]
    assert extra == [0, 0, 3, 2, 3]
    factor = prod(gamma(beta[i, 4]) for i in range(4)) / prod(
        gamma(u) for u in extra[:4] if u
    )
    factor *= gamma(4 - 3) * gamma(4 - 2) * gamma(3 + 2 - 4) / gamma(8 - 3 - 2)
    beta[2, 3] += 1
    k4 = wheel(
        4,
        [4 - beta[0, i] for i in (1, 2, 3)],
        [4 - beta[e] for e in ((1, 2), (2, 3), (1, 3))],
    )
    mixed = linear((factor, vector(k4)))
    assert mixed == (F(19, 1440), -F(1, 120), 0)
    det = det_inverse([v, rat, mixed])[0]
    print(
        "K5 boundary terms",
        terms,
        "rational",
        rat[0],
        "other row",
        *map(str, mixed),
        "det",
        det,
    )
    assert det


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    sharpness(prism())
    print("PASS")
