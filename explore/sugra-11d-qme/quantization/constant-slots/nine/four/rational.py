"""Rank of the extreme weight spaces in ordinary monomial bases, over Q."""

assert __debug__
from functools import cache
from runpy import run_path
from itertools import combinations
from math import lcm
from pathlib import Path
from fractions import Fraction
import flint, sys

path = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(path))
g = run_path(str(path / "marked-two.py"))
two, insert = g["two"], g["insert"]


@cache
def vector(x):
    w, i = x
    a = [0, 0, 0]
    a[i] = 1
    if -1 not in w:
        a[2] = -Fraction(w[i] + 1, w[2] + 1)
    return a


@cache
def bracket(x, y):
    u, v = vector(x), vector(y)
    w, z = x[0], y[0]
    a, b = sum(l * k for l, k in zip(u, z)), sum(l * k for l, k in zip(v, w))
    t = tuple(i + j for i, j in zip(w, z))
    val = [a * i - b * j for i, j in zip(v, u)]
    if not any(val):
        return ()
    assert min(t) >= -1 and t.count(-1) <= 1
    L = (t.index(-1),) if -1 in t else (0, 1)
    assert val == [sum(val[i] * vector((t, i))[j] for i in L) for j in range(3)]
    return tuple(((t, i), val[i]) for i in L if val[i])


def exact(w, h):
    source = two(h, w)
    target = two(h + 1, w)
    f = {t: j for j, t in enumerate(source)}
    D = flint.fmpz_mat(len(target), len(source))
    for row, t in enumerate(target):
        d = {}
        for i, j in combinations(range(len(t)), 2):
            if i > h:
                continue
            for z, k in bracket(t[i], t[j]):
                if j > h:
                    q = t[:i] + t[i + 1 : j] + (z,) + t[j + 1 :]
                    sign = (-1) ** (i + 1)
                else:
                    q, sign = insert(t[:i] + t[i + 1 : j] + t[j + 1 : h + 1], z)
                    if not sign:
                        continue
                    q += t[h + 1 :]
                    sign *= (-1) ** (i + j)
                d[f[q]] = d.get(f[q], 0) + sign * k
        den = lcm(*(v.denominator for v in d.values()))
        assert den % 1009 and den % 1013
        for j, v in d.items():
            D[row, j] = int(den * v)
    r = D.rank()
    print("rational", h, *w, len(source), len(target), r, flush=True)
    return r


for w, expected in [
    ((13, -3, -3), 2),
    ((13, -2, -4), 0),
    ((12, -2, -3), 3),
    ((12, -1, -4), 0),
    ((9, -2, -3), 2),
    ((9, -1, -4), 0),
]:
    h = 4 if w[0] > 10 else 3
    n = len(two(h, w)) - exact(w, h - 1) - exact(w, h)
    print("multiplicity", h, *w, n, flush=True)
    assert n == expected
