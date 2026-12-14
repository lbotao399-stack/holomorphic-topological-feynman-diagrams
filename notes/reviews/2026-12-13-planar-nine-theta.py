"""Independent ordered-time integration and scalar mass for the nine-form test."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
import json
from math import factorial, prod
from pathlib import Path
from subprocess import check_output
import sys

HERE = Path(__file__).resolve()
SOURCE = (
    HERE.parents[2]
    / "explore/sugra-11d-qme/curvature-coupling"
    / "third-order/constant-forms/planar-nine/theta.json"
)


def gamma(m):
    """Gamma(m+1/2) divided by sqrt(pi)."""
    return prod((Q(2 * i + 1, 2) for i in range(m)), start=Q(1))


def mass(shape):
    return prod(gamma(6 - n) / factorial(n - 1) for n in shape) / (2 * gamma(6))


def wick(shape):
    edges = []
    pos = 1
    for length in shape:
        path = [0, *range(pos, pos + length - 1), 11]
        pos += length - 1
        edges.extend(zip(path, path[1:]))
    counts = Counter()
    for orient in range(2**13):
        tails = [edge[(orient >> i) & 1] for i, edge in enumerate(edges)]
        outgoing = [[] for _ in range(12)]
        for i, v in enumerate(tails):
            outgoing[v].append(i)
        if len(outgoing[0]) % 2 or len(outgoing[11]) % 2:
            continue
        interior = [i for i in range(1, 11) if len(outgoing[i]) == 1]
        if len(interior) != 1:
            continue
        odd = interior[0]
        counts[odd] += 1
        outgoing[odd].append(13)
        pairs = [r for r in outgoing if r]
        assert len(pairs) == 7 and all(len(r) == 2 for r in pairs)
        cross = sum(a > b for a, b in combinations(tails, 2))
        for flip in range(128):
            left = []
            parity = cross
            for i, (a, b) in enumerate(pairs):
                if (flip >> i) & 1:
                    a, b = b, a
                parity += b != 13 and (a == 13 or a < b)
                left.extend((a, b))
            for e in reversed(range(13)):
                j = left.index(e)
                parity += j
                left.pop(j)
            assert left == [13] and parity % 2 == 0
    assert counts == Counter({i: 4 for i in range(1, 11)})
    return sum(counts.values()) * 128


def run(exe):
    ref = json.loads(SOURCE.read_text())
    totals = {}
    rows = []
    for y in (3, 4):
        diffs = [i - j for i, j in combinations((-2, -y, 1, 0), 2)]
        planar = prod(diffs) * sum(x * x for x in diffs)
        # M has three nonzero cyclic off-diagonal entries, each is
        # a sum of two slots. tr(M^3)^2 is nine times their squared product.
        transverse = 3**2 * factorial(2) ** 3
        total = Q()
        for shape in combinations_with_replacement(range(1, 7), 3):
            if sum(shape) != 13:
                continue
            name = "".join(map(str, shape))
            row = next(r for r in ref["rows"] if r["y"] == y and r["shape"] == name)
            result = check_output([exe, name, str(y)], text=True).split()
            survivors, groups, live = map(int, result[:3])
            val = Q(result[3])
            assert val == Q(row["numerator_mean"])
            assert live == row["nonzero_transfer"]
            symmetry = 2 * prod(factorial(x) for x in Counter(shape).values())
            weight = mass(shape) / symmetry
            assert weight * val == Q(row["weighted"])
            assert planar == row["planar"]
            total += weight * val
            rows.append(
                dict(
                    shape=name,
                    y=y,
                    determinants=factorial(10) // 8,
                    nonzero=survivors,
                    planar_assignments=groups,
                    nonzero_transfers=live,
                    mean=str(val),
                    scalar_mass=str(mass(shape)),
                    automorphisms=symmetry,
                    weighted_mean=str(weight * val),
                )
            )
        heat = -total / 2**12
        coefficient = heat / (planar * transverse)
        assert coefficient == Q(ref["heat_coefficient"])
        totals[y] = dict(
            sum_before_heat=str(total),
            heat=str(heat),
            planar=planar,
            transverse=transverse,
            coefficient=str(coefficient),
        )
    return dict(
        wick_tests={
            r["shape"]: wick(tuple(map(int, r["shape"]))) for r in rows if r["y"] == 3
        },
        rows=rows,
        totals=totals,
    )


if __name__ == "__main__":
    print(json.dumps(run(sys.argv[1]), indent=2))
