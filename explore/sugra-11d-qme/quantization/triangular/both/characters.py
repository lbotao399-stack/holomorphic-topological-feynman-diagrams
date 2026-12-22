"""Exterior-output characters on alternating positive-degree transverse functions."""

from itertools import combinations, permutations
from collections import Counter
from functools import cache
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from transverse import profiles


def weights(s):
    for i in range(s + 1):
        for j in range(s - i + 1):
            yield i, j, s - i - j


@cache
def dual_weights(k, s, t):
    # Weyl alternating coefficients of the weight required on the ordinary inputs.
    required = Counter()
    for a in weights(s):
        for b in weights(t):
            if s == t and a >= b:
                continue
            for e in combinations(range(3), k):
                for w in permutations((2, 1, 0)):
                    z = tuple(
                        -4 + a[l] + b[l] + int(l in e) + 2 - l - w[l] for l in range(3)
                    )
                    sign = (-1) ** sum(
                        i < j for k0, i in enumerate(w) for j in w[k0 + 1 :]
                    )
                    required[z] += sign
    return required


def data(k, T):
    for p, H in T.items():
        if len(p) < 2:
            continue
        m = 12 - k - sum(p)
        for s in range(1, m // 2 + 1):
            t = m - s
            d = sum(sign * H[z] for z, sign in dual_weights(k, s, t).items())
            if d:
                assert d > 0 and max(p) <= 9
                yield p, s, t, d


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    T = profiles(10)
    dim = Counter()
    for k in range(4):
        for p, s, t, d in data(k, T):
            dim[k, len(p)] += d
            if (k == 0 and 2 <= len(p) <= 8) or (k == 1 and 3 <= len(p) <= 7):
                print(k, s, t, "".join(map(str, p)), d)
    assert [dim[0, q] for q in range(2, 9)] == [35, 352, 1346, 2444, 2316, 1174, 311]
    assert [dim[1, q] for q in range(3, 8)] == [637, 1876, 2608, 1848, 667]
    assert [[dim[k, q] for k in range(4)] for q in range(2, 5)] == [
        [35, 84, 71, 21],
        [352, 637, 391, 80],
        [1346, 1876, 863, 126],
    ]
