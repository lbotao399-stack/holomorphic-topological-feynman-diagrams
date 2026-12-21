"""Direct checks of orthogonal annulus, sphere and first-disk reversal signs."""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import comb
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from descendant_disk import operation


def merge(*blocks):
    seq = sum((tuple(x) for x in blocks), ())
    if len(set(seq)) != len(seq):
        return 0
    return (-1) ** sum(i > j for i, j in combinations(seq, 2))


def annulus(d):
    # Last wave = minus all coordinate waves. Coefficient labels 0..d,
    # exterior frame labels d+1..2d in the same graded algebra.
    wave = tuple(range(d + 1))
    frame = tuple(range(d + 1, 2 * d + 1))
    ratios = []
    for r in range(2, d, 2):
        s = d + 1 - r
        if s < r:
            continue
        split = 0
        for block in (wave[:r], wave[r:]):
            other = tuple(i for i in wave if i not in block)
            a, b = len(block), len(other)
            for j in block:

                def fix(i, j=j):
                    return frame[i if i != d else j]

                first = tuple(fix(i) for i in block if i != j)
                last = tuple(fix(i) for i in other)
                left = tuple(sorted(last))
                right = tuple(sorted(first))
                # The last wave contributes -1, theta's are in slot order.
                split += (
                    F((-1) ** (a - 1 + b + int(j != d)), 2 * a)
                    * merge(first, left)
                    * merge(last, right)
                    * merge((j,), tuple(i for i in block if i != j), left, other, right)
                )
        assert split == 1
        # Bare half-adjoint evaluated on H=diag(1,-1,0,...), tr(H^even)=2.
        count = F(comb(d + 1, r), 1 + (r == s))
        ratios.append(4 * count * F(-1, 2) * split)
    n = 2**d
    weights = [1, -1] + [0] * (n - 2)
    wheel = F(sum((a + b) ** (d + 1) for a, b in combinations(weights, 2)), 2)
    assert wheel + sum(ratios) == 0
    return wheel, ratios


def sphere(d):
    # lambdas, d ghosts, and d exterior variables, all odd.
    frame = tuple(range(d + 2, 2 * d + 2))
    out = Counter()
    for slots in product(range(3), repeat=d):
        p, q, t = ([i for i, a in enumerate(slots) if a == b] for b in range(3))
        i, j, k = map(len, (p, q, t))
        if not (i % 2 and j % 2 and k % 2):
            continue
        u, v, w = (tuple(frame[a] for a in b) for b in [p, q, t])
        support = tuple(sorted(p + q))
        grad = tuple(2 + a for a in support)
        left = merge((0,), tuple(2 + a for a in p), (1,), tuple(2 + a for a in q))
        sign = (-1) ** (i + j) * merge(sorted(u + v), w)
        right = sign * merge((0,), u, (1,), v, grad, w)
        assert left == right
        out[tuple(sorted((i, j, k)))] += 1
    return len(out), sum(out.values())


def reversal(k, level):
    m = k + 2 * level
    sign = (-1) ** (m + 1 + comb(m, 2))
    symbol = operation(k, level)
    for ids, val in symbol.items():
        # The closed momentum has label -1 and keeps its first position.
        rev = tuple(i if i < 0 else m - 1 - i for i in ids)
        assert (
            sign * merge(rev) * symbol[tuple(sorted(rev))]
            == (-1) ** (k + level + 1) * val
        )
    return len(symbol)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for d in [3, 5, 7, 9]:
        w, r = annulus(d)
        print(
            "dimension",
            d,
            "half adjoint",
            w,
            "exchanges",
            *r,
            "sphere triples / tests",
            *sphere(d),
        )
    print(
        "reversed symbol coefficients",
        sum(reversal(k, level) for k in range(10) for level in range(5)),
    )
