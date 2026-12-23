"""Exact normal extension tests at T = 33, h = 1, R = 3."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
from math import gcd, prod
from pathlib import Path
from runpy import run_path


def solve(rows, dim):
    """Integer elimination, rational back substitution and full residual."""
    old = {}
    for eq in sorted(rows, key=len):
        row = {k: v for k, v in eq.items() if v}
        while row:
            k = min(row)
            assert k < dim, "inconsistent right-hand side"
            if k not in old:
                old[k] = row
                break
            prev = old[k]
            a, b = row[k], prev[k]
            c = gcd(a, b)
            a, b = a // c, b // c
            if b != 1:
                row = {j: b * x for j, x in row.items()}
            for j, x in prev.items():
                y = row.get(j, 0) - a * x
                if y:
                    row[j] = y
                else:
                    row.pop(j, None)
            if row and (g := gcd(*row.values())) > 1:
                row = {j: x // g for j, x in row.items()}
    ans = [Q(0)] * dim + [Q(1)]
    for k, row in sorted(old.items(), reverse=True):
        ans[k] = -sum(v * ans[j] for j, v in row.items()) / Q(row[k])
    assert all(sum(v * ans[j] for j, v in row.items()) == 0 for row in rows)
    return len(old)


# A label (k,i,j) means H for k=0 and R for k=1.
def fields(n, ell):
    return [
        (k, i, j)
        for k in (0, 1)
        for i in range(13)
        for j in range(13)
        if valid(n, ell, (k, i, j))
    ]


def wt(n, ell, x):
    k, i, j = x
    return i + j + ((n - ell) * i + ell * j) // n - 3 * (1 - k)


def valid(n, ell, x):
    k, i, j = x
    return (
        k <= 1
        and min(i, j) >= 0
        and (i - j) % n == 0
        and (k or (n - ell) * i + ell * j >= n)
        and 1 <= wt(n, ell, x) <= 9
    )


def charge(x):
    return x[1] - x[2]


def occupants(n, ell, allq=False):
    fs = fields(n, ell)

    def go(left, q, ix, w):
        if not left:
            if q == 0 or (allq and q > 0):
                yield w
            return
        for k in range(ix, len(fs)):
            if (d := wt(n, ell, fs[k])) <= left:
                yield from go(left - d, q + charge(fs[k]), k, w + (fs[k],))

    yield from go(9, 0, 0, ())


def bracket(x, y):
    k, i, j = x
    s, a, b = y
    v = i * b - j * a if k + s <= 1 else 0
    return v, (k + s, i + a - 1, j + b - 1)


def contract(x):
    k, i, j = x
    if k:
        return (0, 1)
    assert i == j
    return (-i, 0)


def area(a, b):
    return a[0] * b[1] - a[1] * b[0]


def toric_value(u, w):
    m = (1, 1)
    if len(w) == 1:
        if wt(2, 1, u) > 6:
            return 0
        a = contract(u)
        b = contract(w[0])
        return area(m, a) * area(m, b) * (1 if wt(2, 1, u) == 3 else -1)
    if len(w) == 2:
        a, b, c = map(contract, (u, *w))
        return area(a, b) * area(m, c) + area(a, c) * area(m, b)
    return 0


def shift(m, x):
    k, i, j = x
    assert i >= m
    return k, i - m, j + m


def permute(x):
    k, i, j = x
    return k, j, i


def data(n, ell, p, order):
    """Rows on exterior X,Z and polarized symmetric Y, then block and toric tests."""
    cut = order + 2 + p
    basis = []
    ext = []
    equiv = []
    target = []
    for w in occupants(n, ell, n == 2):
        if sum(x[0] for x in w) != p:
            continue
        occ = set(w)
        q = sum(map(charge, w)) // 2
        if not q and len(w) <= cut + 1:
            for x, z in combinations(sorted(occ), 2):
                rest = list(w)
                rest.remove(x)
                rest.remove(z)
                ext.append((x, z, tuple(rest)))
        if len(w) > cut:
            continue
        for x in sorted(occ):
            rest = list(w)
            rest.remove(x)
            orig = x, tuple(rest)
            if not q:
                basis.append(orig)
                if all(not charge(v) for v in occ):
                    target.append((orig, toric_value(*orig)))
            if n == 2 and q == 0:
                sign = (-1) ** (sum(t[1] for t in w) + cut - len(w))
                mirror = (permute(x), tuple(sorted(map(permute, rest))))
                vec = Counter({orig: 1})
                vec[mirror] -= sign
                equiv.append(vec)
            if n == 2 and q == cut - len(w) + 1:
                v = Counter({orig: 1})
                for _ in range(q):
                    z = Counter()
                    for (a, b), c in v.items():
                        if a[1]:
                            z[shift(1, a), b] += a[1] * c
                        for i, y in enumerate(b):
                            if y[1]:
                                s = tuple(sorted(b[:i] + (shift(1, y),) + b[i + 1 :]))
                                z[a, s] += y[1] * c
                    v = z
                equiv.append(v)
    ix = {g: i for i, g in enumerate(basis)}
    rows = []
    for x, z, w in ext:
        row = Counter()

        def ins(c, v, b, row=row):
            if not c:
                return
            key = v, tuple(sorted(b))
            if key in ix:
                row[ix[key]] += c
            else:
                assert len(b) >= cut, key

        c, t = bracket(x, z)
        ins(-c, t, w)
        ins(charge(x), z, w + (x,))
        ins(-charge(z), x, w + (z,))
        for j, y in enumerate(w):
            c, t = bracket(x, y)
            ins(-c, z, w[:j] + (t,) + w[j + 1 :])
            c, t = bracket(z, y)
            ins(c, x, w[:j] + (t,) + w[j + 1 :])
        rows.append(row)
    for v in equiv:
        rows.append({ix[k]: c for k, c in v.items()})
    for key, coeff in target:
        rows.append({ix[key]: 1, len(ix): -coeff})
    return basis, rows, target


def check(n, ell, p, o):
    b, r, t = data(n, ell, p, o)
    rank = solve(r, len(b))
    print(n, ell, p, o, len(b), len(r), len(t), rank)
    return len(b), len(r), len(t), rank


def cube():
    g = run_path(str(Path(__file__).with_name("scalar-residue.py")))
    samples = []
    for m in [(1, 3, -4), (1, 5, -6), (2, 3, -5)]:
        b = sum(v * v for v in m) // 2
        c = prod(m)

        def col(second, m=m, b=b):
            return {
                (i, t): Q(1 if max(t) == 2 else 2, 3 * m[i] ** 2 - b)
                * (m[i] if second else 1)
                for t in g["modes"](2)
                for i in range(3)
            }

        a = col(False)
        w = col(True)
        za = g["solve"](m, a)
        zw = g["solve"](m, w)
        br = g["bracket"]

        def extract(z, m=m):
            return g["coefficient"](m, g["toric"](z)) / (3 * g["delta"](m))

        x = extract(br(za, br(za, a)))
        y = extract(g["add"](br(zw, br(za, a)), br(za, br(zw, a)), br(za, br(za, w))))
        assert x == -864 * b**4 + 10152 * b * c**2
        assert y == 864 * b**3 * c - 14112 * c**3
        assert x * y
        samples.append(Q(c**2, b**3))
        print(b, c, x, y)
    assert len(set(samples)) == 3
    print("b^11 c in the cube", 3 * 864**3)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    print("N ell p order variables equations toric rank")
    for n, ell, o in (
        (1, 1, 4),
        (2, 1, 3),
        (3, 1, 1),
        (4, 1, 0),
        (5, 1, 0),
        (5, 2, 0),
        (6, 1, 0),
    ):
        for p in range(3):
            check(n, ell, p, o)
    print("b c [A^3] [A^2 B]")
    cube()
