"""Exact rank of the primitive completion equations by integer pivots."""

import sys
from math import gcd


def certify(path):
    pivots = {}
    with open(path) as f:
        for line in f:
            it = map(int, line.split())
            R = {}
            for i in it:
                v = R.get(i, 0) + next(it)
                if v:
                    R[i] = v
                elif i in R:
                    del R[i]
            while R:
                j = min(R)
                if j not in pivots:
                    pivots[j] = R
                    break
                S = pivots[j]
                a, b = S[j], -R[j]
                m = gcd(a, b)
                a //= m
                b //= m
                T = {
                    i: v
                    for i in R.keys() | S.keys()
                    if (v := a * R.get(i, 0) + b * S.get(i, 0))
                }
                if T:
                    m = gcd(*T.values())
                    if m > 1:
                        T = {i: v // m for i, v in T.items()}
                R = T
    return len(pivots)


if __name__ == "__main__":
    assert __debug__
    r = certify(sys.argv[1])
    assert r == int(sys.argv[2])
    print("integer shear rank", r)
