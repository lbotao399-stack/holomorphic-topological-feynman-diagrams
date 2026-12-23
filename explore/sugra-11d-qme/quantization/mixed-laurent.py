"""The exterior-one Laurent obstruction on the mixed scalar slice."""

import sys
from array import array
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from runpy import run_path

q = run_path(str(Path(__file__).with_name("mixed-regular.py")))
m = q["MOD"]
inv, add = q["inv"], q["add"]
X = (2, 0)
A = (0, 2)
B = (0, 3)
C = (3, 0)


def choices(T, h=0):
    """The signed scaling and excess determine the pole of each input."""
    N = 2 * T + h // 2
    opts = sorted(
        (2 * j + r - 2, r, (j, r))
        for j in range(N // 2 + 1)
        for r in range(2, N + 3 - 2 * j)
        if (j, r) != A
    )
    out = defaultdict(list)

    def rec(start, e, u, mon):
        if not e:
            v = u - (T + 3 - h)
            if v >= 2 and v % 2 == 0 and (v == 2 or B not in mon):
                out[v // 2].append(tuple(sorted(mon)))
            return
        for k in range(start, len(opts)):
            ex, r, key = opts[k]
            if ex > e:
                break
            if B in mon and u + r > T + 5 - h:
                continue
            rec(k, e - ex, u + r, mon + (key,))

    rec(0, N, 0, ())
    return out


act = q["action"]
coefficient = q["coefficient"]
THREE_HALF = q["THREE_HALF"]
cap = 0


def cost(t):
    """Every remaining pole step can consume at most two factors of B."""
    return 2 * t.count(A) + t.count(B)


def mul(a, b):
    out = defaultdict(int)
    for k, v in a.items():
        rem = cap - cost(k)
        if rem < 0:
            continue
        for l, w in b.items():
            if cost(l) <= rem:
                out[tuple(sorted(k + l))] += v * w
    return {t: v % m for t, v in out.items() if v % m}


@cache
def power(j, r, n):
    if j < 0 or r < 2 * n or 4 * n - 4 * j - r > cap:
        return {}
    if n == 1:
        return potential(j, r)
    out = {}
    for i, l in product(range(j + 1), range(2, r - 2 * n + 3)):
        left = potential(i, l)
        if left:
            right = power(j - i, r - l, n - 1)
            if right:
                add(out, mul(left, right), inv(n))
    return out


@cache
def nonlinear(j, r):
    out = {}
    for n in range(max(2, 1 - j), r // 2 + 1):
        add(out, power(j + n - 1, r, n), coefficient(j, r, n))
    return out


@cache
def potential(j, r):
    if 4 - 4 * j - r > cap:
        return {}
    value = inv(coefficient(j, r, 1))
    out = {((j, r),): value}
    add(out, nonlinear(j, r), -value)
    return out


@cache
def mom(r, z):
    if r < 2 or 2 * z < r + 2 or 4 - 4 * (z - r) - r > cap:
        return {}
    if z >= r:
        return {((z - r, r),): 1}
    return nonlinear(z - r, r)


@cache
def comp(p, s, a, l):
    r, z = p - a, l - s + 1
    out = {}
    add(out, mom(r, z), act(p, s, r, z) * inv(l + THREE_HALF * a))
    return out


@cache
def dH(key, hasx):
    """Terms on a commuting moment that yield exactly one X in the output."""
    j, r = key
    z = j + r
    out = []
    for p in range(2, 2 * z - r + 2):
        for s in range((2 * z - r + 1 - p) // 2 + 1):
            if ((p, s) == X) == hasx:
                continue
            poly = {}
            add(poly, mom(r + p - 1, z - s + 1), -act(p, s, r + p - 1, z - s + 1))
            for a in [0, 1]:
                for l in range(1, z + 1):
                    co = comp(p, s, a, l)
                    if not co:
                        continue
                    other = mom(r + a - 1, z - l + 1)
                    if other:
                        add(poly, mul(co, other), -act(a, l, r + a - 1, z - l + 1))
            out.extend(
                ((p, s), tuple(k for k in t if k != A), t.count(A), v if hasx else -v)
                for t, v in poly.items()
            )
    return out


@cache
def dV(key):
    """Terms of the exterior differential containing X."""
    p, s = key
    out = {}
    if p >= 3:
        out[((p - 1, s + 1), ())] = 2 * (s + 1) % m
    for a in [0, 1]:
        for level in range(1, s + 2):
            z = p + 1 - a, s + 1 - level
            for l in range(level):
                for i in range(a + 2, a + 2 * (level - l) + 1):
                    c = i, l
                    if z == X or c == X:
                        other = c if z == X else z
                        mult = (-1 if z == X else 1) * (a * z[1] - level * z[0])
                        for t, v in comp(i, l, a, level).items():
                            out[other, t] = (out.get((other, t), 0) + mult * v) % m
    return [
        (c, tuple(k for k in t if k != A), t.count(A), v)
        for (c, t), v in out.items()
        if v
    ]


def terms(c, b, p, low=1):
    x = c == X
    # yields pole, row and coefficient of D(c b A^{-p}) involving X
    for z, t, w, k in dV(c):
        if p - w >= low:
            yield p - w, (z, tuple(sorted(t + b))), k
    for key, n in Counter(b).items():
        i = b.index(key)
        part = b[:i] + b[i + 1 :]
        for z, t, w, k in dH(key, x):
            if p - w >= low:
                yield p - w, (z if x else c, tuple(sorted(t + part))), -n * k
    if x and p - 1 >= low:
        yield p - 1, (C, b), 6 * p
    # The omitted term for c!=X is -7p X c b B /A^{p+1}, used as the pivot.


def write(t):
    data = array("I", t)
    assert data.itemsize == 4
    if sys.byteorder != "little":
        data.byteswap()
    sys.stdout.buffer.write(data.tobytes())


def generate(T, h, cut, top=0):
    global cap
    src = choices(T, h)
    high = top or max(src)
    assert 1 <= cut <= high <= max(src) and 7 * high < m
    rows = [{} for _ in range(high + 1)]
    n = 0

    def emit(q):
        nonlocal n
        vec = defaultdict(int)
        for p, t, c in q:
            if cut > 1 and t[1].count(B) > 2 * (p - cut):
                continue
            if t not in rows[p]:
                rows[p][t] = n
                n += 1
            vec[rows[p][t]] += c
        vals = [(i, v % m) for i, v in vec.items() if v % m]
        out = [len(vals)]
        for i, v in vals:
            out.extend([i, v])
        write(out)

    write([m, T, h, high, cut])
    for p in range(high, cut - 1, -1):
        # The cap only decreases. Earlier cached terms are filtered at emission.
        cap = 2 * (p - cut) if cut > 1 else 10000
        for f in (mom, power, nonlinear, potential, comp):
            f.cache_clear()
        write([len(src[p])])
        for b in src[p]:
            emit(terms(X, b, p, cut))
        free = []
        piv = []
        for (c, b), row in sorted(rows[p].items(), key=lambda r: (len(r[0][1]), r[0])):
            if p == 1 or B not in b:
                free.append(row)
            else:
                piv.append((row, c, b[1:]))
        write([len(free), len(piv)])
        write(free)
        write(row for row, c, b in piv)
        if p > cut:
            cap = max(0, cap - 2)
            for _, c, b in piv:
                emit(terms(c, b, p - 1, cut))
        rows[p] = {}


if __name__ == "__main__":
    generate(*map(int, sys.argv[1:]))
