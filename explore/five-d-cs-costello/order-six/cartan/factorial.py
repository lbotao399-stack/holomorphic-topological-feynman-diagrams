"""Factorial transform of the three exterior columns at fixed interior matrix."""

import repeat as rp
import json, sys
from itertools import product
from fractions import Fraction as Q
from math import factorial, prod
from flint import fmpz_mat as Z
from functools import cache


def split(n, d):
    if n == 1:
        yield (d,)
        return
    for k in range(d + 1):
        for r in split(n - 1, d - k):
            yield (k,) + r


@cache
def cub(s, D):
    assert D >= 0 and s > 0
    h = D // 2
    d = 2 * h + 1
    t = []
    for k in range(h + 1):
        q = Q(
            (-1) ** (h - k) * (s + 2 * k) ** (d - D) * factorial(s + D - 1),
            4**h * factorial(h - k) * factorial(s + h + k),
        )
        for v in split(s, k):
            t.append((tuple(1 + 2 * x for x in v), q))
    for v in split(s, D):
        assert sum(q * prod(w**e for w, e in zip(u, v)) for u, q in t) == prod(
            map(factorial, v)
        ), (s, D, v)
    return t


@cache
def setup(k):
    T = rp.disks[k]
    E = rp.lf.dm.tri.diags(T)
    n = [sum(i in e for e in E) for i in range(9)]
    p = [12 - d for d in n[3:]]
    s = n[:3]
    H = [(i - 3, j - 3) for i, j in E if i >= 3]
    I = [j - 3 for i, j in E if i < 3]
    assert all(1 <= i <= 6 for i in s)
    cols = [cub(a, b - a) for a, b in zip(s, (5, 7, 6))]
    return T, p, H, I, cols


def integrate(k, r=None, h=None):
    T, p, H, I, cols = setup(k)
    if r is None:
        r = [1] * 6
    if h is None:
        h = [1] * len(H)
    M = Z([[r[i] * int(i == k) for i in range(6)] for k in range(6)])
    for (i, j), c in zip(H, h):
        M[i, i] += c
        M[j, j] += c
        M[i, j] -= c
        M[j, i] -= c
    U = int(M.det())
    N = Z([[int(c * U) for c in w] for w in M.inv().tolist()])
    total = Q(0)
    for args in product(*cols):
        F = sum((a for a, w in args), ())
        c = prod(w for a, w in args)
        row = [0] * 6
        for i, u in zip(I, F):
            row[i] += u
        v = list(map(int, (N * Z([row]).transpose()).entries()))
        t = [U * v[i] * u for i, u in zip(I, F)] + [
            v[i] * v[j] * u for (i, j), u in zip(H, h)
        ]
        P = rp.lf.moving_sign.cleared(T, t)
        z = Q(P, U ** len(H) * prod(x**d for x, d in zip(v, p)))
        assert z.denominator == 1
        total += c * z
    assert total.denominator == 1
    return U, int(total)


def checks():
    signs = rp.lf.dm.receipt("signs")["classes"]
    out = {}
    for k, group in signs.items():
        rows = {}
        for kind, ids in group.items():
            for i in ids:
                T, p, H, I, cols = setup(i)
                E = rp.lf.dm.tri.diags(T)
                assert E == [(a, b) for a, b in E if a < 3] + [
                    (a + 3, b + 3) for a, b in H
                ]
                U, z = integrate(i)
                if kind != "changing":
                    assert z != 0 and ((z > 0) == (kind == "positive"))
                rows[str(i)] = dict(nodes=prod(map(len, cols)), determinant=U, value=z)
                print(k, i, z, file=sys.stderr, flush=True)
        out[k] = rows
    assert sum(map(len, out.values())) == 97
    return out


if __name__ == "__main__":
    print(json.dumps(checks(), indent=2))
