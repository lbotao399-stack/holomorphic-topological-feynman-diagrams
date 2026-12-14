"""Exact integer, simplex and exterior checks for handle-descent.md."""

from collections import defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement
from math import comb, factorial
from pathlib import Path
import json
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "code"))
import ternary_product as boundary


def rank(columns):
    """Sparse rational elimination. Keys need only admit a total order."""
    pivots = {}
    for col in columns:
        v = {row: Fraction(x) for row, x in col.items() if x}
        while v:
            k = min(v)
            scale = v[k]
            if k not in pivots:
                pivots[k] = {r: x / scale for r, x in v.items()}
                break
            for row, x in pivots[k].items():
                v[row] = v.get(row, 0) - scale * x
                if not v[row]:
                    del v[row]
    return len(pivots)


@cache
def moment(a, b, c, d):
    """Integral of (1-r)^a r^b (1-s)^c s^d on r+s<=1."""
    return sum(
        Fraction(
            (-1) ** j * comb(c, j) * factorial(b) * factorial(a + d + j + 1),
            (d + j + 1) * factorial(b + a + d + j + 2),
        )
        for j in range(c + 1)
    )


def triangle(n):
    # Transfer from p^i q^(n-i), output powers indexed by p.
    columns = []
    for i in range(n + 1):
        v = defaultdict(Fraction)
        for a in range(i + 1):
            for b in range(n - i + 1):
                v[a + b] += comb(i, a) * comb(n - i, b) * moment(a, b, n - i - b, i - a)
        columns.append([v[k] for k in range(n + 1)])
    for i, v in enumerate(columns):
        assert v == columns[n - i][::-1]
        # Apply transfer to p^i (p+q)^(n-i) and expand the claimed answer.
        for k in range(n + 1):
            observed = sum(comb(n - i, t) * columns[i + t][k] for t in range(n - i + 1))
            predicted = sum(comb(n - j, k - j) for j in range(min(i, k) + 1))
            assert observed == Fraction(predicted, (i + 1) * (i + 2))
    return str(Fraction(1, factorial(n + 1) * factorial(n + 2)))


def commutator(a, b):
    result = defaultdict(int)
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if j == k:
                result[i, l] += x * y
            if i == l:
                result[k, j] -= x * y
    return {r: x for r, x in result.items() if x}


def anticommutator(a, b, z):
    result = defaultdict(int, commutator(a, commutator(b, z)))
    for key, x in commutator(b, commutator(a, z)).items():
        result[key] += x
    return {r: x for r, x in result.items() if x}


def colors(n):
    units = [{(i, j): 1} for i in range(n) for j in range(n)]
    off = {(i, j): 1 for i in range(n) for j in range(n) if i != j}
    basis = [{k: 1} for k in off] + [
        {(i, i): 1, (i + 1, i + 1): -1} for i in range(n - 1)
    ]
    a = {(i, i): 2 * i - n + 1 for i in range(n)}

    def pair(x, y):
        return {
            (i, r): t
            for i, z in enumerate(units)
            for r, t in anticommutator(x, y, z).items()
        }

    def joint(z):
        return {
            (i, r): t
            for i, b in enumerate((a, off))
            for r, t in anticommutator(a, b, z).items()
        }

    m = rank(pair(x, y) for x, y in combinations_with_replacement(basis, 2))
    d = rank(joint(z) for z in units)
    assert (d, m) == (n * n - 1, comb(n * n, 2))
    return {"N": n, "traceless_joint_rank": d, "symmetric_pair_rank": m}


def one(x):
    return {(x,): 1}


def transpose(poly):
    return {w: v * (-1) ** sum(x[2] == 1 for x in w) for w, v in poly.items()}


def contraction(w, v):
    """Coefficient of the ordered removal of a word v from an exterior word w."""
    if not set(v) <= set(w):
        return {}
    rest = tuple(x for x in w if x not in v)
    assert len(rest) + len(v) == len(w)
    _, sign = boundary.signed_word(v + rest)
    return {rest: sign}


def saturated():
    c = boundary
    colors = range(3)
    first = [c.letter("ghost", 0, i, [j]) for i in colors for j in range(2)]
    seconds = [
        c.letter("ghost", 0, i, [j, k])
        for i in colors
        for j, k in ((0, 0), (0, 1), (1, 1))
    ]
    pair = {(first[i], first[i + 1]): 1 for i in (0, 2, 4)}
    top = c.mul(pair, pair, pair)
    ((vol, volume),) = top.items()
    assert volume == 6
    triple = c.mul(*map(c.graviton, colors))
    q1 = c.first_fan(triple)
    q2 = c.second_fan_on_inputs()
    test = tuple(c.letter("gamma", i, 2) for i in colors) + (seconds[0], seconds[5])
    raw = c.value(q2, test)
    assert raw == -12
    physical = Fraction(-raw, 8 * 48 * 32**2)
    assert physical == Fraction(1, 32768)
    for poly in (top, triple, q1):
        assert transpose(poly) == poly
    assert transpose(q2) == c.plus((q2, -1))
    ranks = []
    for i in range(7):
        images = [c.mul(q1, {w: 1}) for w in combinations(first, i)]
        count = rank(images)
        assert count == comb(6, i) - (i == 6)
        ranks.append(count)
    product = c.mul(triple, top)
    assert not c.classical(product)
    assert not c.first_fan_displaced(product)
    two = c.mul(q2, top)
    assert two and not c.classical(two)
    # Hessian derivatives with the constant ghost terms omitted only when
    # constructing the equivariant dual. Test primitives with all terms.
    quadratics = []
    holes = []
    for u in seconds:
        q = {w: v for w, v in c.classical(one(u)).items() if set(w) <= set(first)}
        norm = sum(v * v for v in q.values())
        holes.append(
            c.plus(*[(contraction(vol, w), volume * v / norm) for w, v in q.items()])
        )
        quadratics.append(q)
    for i, q in enumerate(quadratics):
        for j, h in enumerate(holes):
            assert c.mul(q, h) == (top if i == j else {})
    lift = c.plus(*[(c.mul(one(u), h), 1) for u, h in zip(seconds, holes)])
    assert c.classical(lift) == c.plus((top, 9))
    assert c.classical(c.mul(lift, triple)) == c.plus((product, 9))
    repair = c.mul(lift, q2)
    assert transpose(repair) == repair
    assert c.classical(repair) == c.plus((two, 7))
    assert not c.first_fan_displaced(repair)
    return {
        "triple_terms": len(triple),
        "one_loop_terms": len(q1),
        "two_loop_terms": len(q2),
        "one_loop_ranks": ranks,
        "two_loop_ig2_over_pi4": str(physical),
        "saturated_terms": len(product),
        "saturated_two_loop_terms": len(two),
        "repair_terms": len(repair),
        "dual_pairings": len(holes) ** 2,
        "classical_multipliers": [9, 7],
    }


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "transfer_determinants": [triangle(n) for n in range(17)],
                "matrix_colors": [colors(n) for n in range(2, 7)],
                "SU2": saturated(),
            },
            indent=2,
        )
    )
