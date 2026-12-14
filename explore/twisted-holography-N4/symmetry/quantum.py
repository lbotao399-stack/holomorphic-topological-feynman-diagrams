"""Punctured two-hit point operation with one flux and four regular fluctuations."""

from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path
import json, sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "iib-bcov/operator"))
from marked_hexagon import tensor, quadrature, coefficient_sign


def sign(a):
    return (-1) ** sum(y < x for j, x in enumerate(a) for y in a[j + 1 :])


@lru_cache(None)
def block(omit, at, root):
    # Columns are the optional single odd root variable, then sites one to five.
    # root = 0 or 5 selects one end of the cut, 6 fills both ends, -1 neither.
    rows = []
    for e in range(6):
        if e in omit:
            continue
        v = [int(e == j) - int((e + 1) % 6 == j) for j in range(1, 6)]
        if root >= 0:
            v = [(int(e == 0) - int(e == 5)) * int(root == e or root == 6)] + v
        rows.append(v)
    if at:
        rows.append([0] * (root >= 0) + [int(at == j) for j in range(1, 6)])

    # Signed expansion of the incidence rows, including possible duplicated paths.
    def expand(rows):
        if not rows:
            return 1
        return sum(
            z * (-1) ** i * expand([r[:i] + r[i + 1 :] for r in rows[1:]])
            for i, z in enumerate(rows[0])
            if z
        )

    assert len(rows[0]) == len(rows)
    return expand(rows)


def shifted(j, a, b, root):
    # Direct exterior product, final two rows are the marked bivector.
    order = [a] + list(range(5)) * 5
    result = {}
    for miss in set(permutations((*range(5), b))):
        c = (-1) ** sum(miss) * sign(order)
        for axis in range(5):
            c *= block(
                tuple(e for e, x in enumerate(miss) if x == axis),
                j if axis in (a, b) else 0,
                root if axis == a else -1,
            )
            if not c:
                break
        if c:
            colors = [k for x in miss for k in range(5) if k != x] + [a, b]
            result[miss] = c * sign(colors)
    return result


def exterior():
    counts = Counter()
    for j, a, b in product(range(1, 6), range(5), range(5)):
        if a == b:
            continue
        first, last, both = (shifted(j, a, b, e) for e in [0, 5, 6])
        assert both == tensor(j, b)
        assert all(
            first.get(m, 0) + last.get(m, 0) == both.get(m, 0)
            for m in set(first) | set(last) | set(both)
        )
        counts.update(dict(first=len(first), last=len(last), total=len(both), orders=1))
    return dict(counts)


def integrated():
    # Order the momenta as the five basis covectors in vertex order.
    # j is the position of the normal covector, b+1 of the surviving vector axis.
    nodes = quadrature()
    assert [coefficient_sign(e) for e in range(6)] == [-1, 1, -1, 1, -1, 1]
    total = Q(0)
    out = []
    for j, b in product(range(1, 6), range(5)):
        if j == b + 1:
            continue
        terms = shifted(j, (b + 1) % 5 if (b + 1) % 5 != j - 1 else (b + 2) % 5, b, 6)
        value = Q(0)
        for times, den, w in nodes:
            y = [
                [den * int(k < e) - sum(times[k + 1 :]) for k in range(5)]
                for e in range(6)
            ]
            odd = sum(
                c * prod(y[e][k] for e, k in enumerate(m)) for m, c in terms.items()
            )
            # Restoring the ordered heat facet gives -t_e before summation.
            value -= w * Q(odd, den**6)
        assert value == Q(min(j, b + 1) * (6 - max(j, b + 1)), 42 * factorial(5))
        # Three remaining scalar labels can occur in either orientation.
        total += factorial(3) * value / 2
        out.append([j, b + 1, str(value)])
    assert total == Q(1, 24)
    return dict(nodes=len(nodes), ordered=out, total=str(total))


def puncture():
    # For z=|w_3|^2/s the normalized residue averages z^k to 2/((k+1)(k+2)).
    # The shifted coefficient contains z^2/2.
    assert Q(1, 2) * Q(2, 3 * 4) == Q(1, 12)
    # Test angular reduction of derivatives through order 12 before and after
    # commuting the holomorphic derivatives past the two factors of w_3.
    count = 0
    for i, j, k in product(range(13), repeat=3):
        if i + j + k > 12:
            continue
        # w3^2 U'' + derivative hits on w3^2. Pair against w1^i w2^j w3^k.
        answer = Q(0)
        for d, c in enumerate([1, 2 * k, k * (k - 1)]):
            if not c:
                continue
            answer += Q(
                c
                * (-1) ** (i + j + k + 2 - d)
                * factorial(i)
                * factorial(j)
                * factorial(k + 2 - d),
                24,
            )
        assert answer == Q(
            (-1) ** (i + j + k) * factorial(i) * factorial(j) * factorial(k), 12
        )
        count += 1
    return count


if __name__ == "__main__":
    print(
        json.dumps(
            dict(exterior=exterior(), simplex=integrated(), residues=puncture()),
            indent=2,
        )
    )
