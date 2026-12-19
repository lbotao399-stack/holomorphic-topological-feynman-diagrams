"""An integral contraction on the full *linear* jet complex at F_12 = g = 1.

The weights in the program are derivative multi-indices, not principal
degrees. Derivatives are actual Taylor derivatives, with no factorial.
Both the density field and all closed-form relations are included.
"""

from functools import lru_cache
from itertools import combinations_with_replacement
from math import comb

import sympy as sp

P = (1, 1, 0, 0, 0)
N = (0, 0, 1, 1, 1)
UNITS = tuple(tuple(int(i == j) for i in range(5)) for j in range(5))


def add(a, b, sign=1):
    return tuple(x + sign * y for x, y in zip(a, b, strict=True))


def powers(k):
    for a in combinations_with_replacement(range(5), k):
        yield tuple(a.count(i) for i in range(5))


def xs(a):
    return tuple(i for i in range(5) if min(add(a, UNITS[i])) >= 0)


def forms(b):
    return tuple(i for i, x in enumerate(b) if x) if min(b) >= 0 else ()


def plane(a):
    # X^1 = d_2 h, X^2 = -d_1 h. All transverse components vanish.
    return int(min(add(a, P)) >= 0 and a[2:] == (0, 0, 0) and sum(a) >= -1)


@lru_cache(None)
def vector(x, f, nu):
    # Odd X to even F at b=a+N. At b the closed-form relation gives
    # F_ij = F_kj - F_ki, k the first occupied derivative/form index.
    m = sp.zeros(max(len(f) - 1, 0) + nu, len(x))
    for col, i in enumerate(x):
        if i < 2:
            continue
        j, k = sorted({2, 3, 4} - {i})
        assert j in f and k in f
        sign = (-1) ** (i - 2)
        for r, t in enumerate(f[1:]):
            m[r, col] = sign * (int(t == k) - int(t == j))
    return sp.ImmutableMatrix(m)


@lru_cache(None)
def even(f, nu, x):
    # At b, F and the density nu_(b-P) go to X at b-P.
    m = sp.zeros(len(x), max(len(f) - 1, 0) + nu)
    for col, j in enumerate(f[1:]):
        i = f[0]
        if i < 2:
            m[x.index(1 - i), col] += (-1) ** (1 - i)
        if j < 2:
            m[x.index(1 - j), col] -= (-1) ** (1 - j)
    if nu:
        assert len(x) == 5
        for r in range(5):
            m[r, -1] = 1
    return sp.ImmutableMatrix(m)


def matrix_x(a):
    b = add(a, N)
    return vector(xs(a), forms(b), int(min(add(b, P, -1)) >= 0))


def matrix_f(b):
    a = add(b, P, -1)
    return even(forms(b), int(min(a) >= 0), xs(a))


@lru_cache(None)
def split(d, p):
    # Return the section on a basis of the image, orthogonal to restriction.
    cols = list(d.rref()[1])
    u = sp.eye(d.cols)[:, cols]
    incl = sp.zeros(d.cols, 0)
    if p.rows:
        idx = next(i for i, t in enumerate(p) if t)
        incl = sp.eye(d.cols)[:, idx : idx + 1] / p[idx]
        assert p * incl == sp.eye(1)
        u -= incl * p * u
    assert p * u == sp.zeros(p.rows, u.cols)
    return sp.ImmutableMatrix(incl), sp.ImmutableMatrix(u)


def proj(a):
    x = xs(a)
    if not plane(a):
        return sp.ImmutableMatrix(sp.zeros(0, len(x)))
    return sp.ImmutableMatrix([[int(i == 0) - int(i == 1) for i in x]])


def zero(d):
    return sp.ImmutableMatrix(sp.zeros(0, d.cols))


@lru_cache(None)
def contraction(d0, d1, p0, p1):
    assert d1 * d0 == sp.zeros(d1.rows, d0.cols)
    assert p1 * d0 == sp.zeros(p1.rows, d0.cols)
    _, u = split(d0, p0)
    j, v = split(d1, p1)
    basis = (d0 * u).row_join(j).row_join(v)
    assert basis.rows == basis.cols and abs(basis.det()) == 1
    h = u * basis.inv()[: u.cols, :]
    assert p0 * h == sp.zeros(p0.rows, h.cols)
    assert h * v == sp.zeros(h.rows, v.cols)
    assert h * j == sp.zeros(h.rows, j.cols)
    return sp.ImmutableMatrix(h)


@lru_cache(None)
def local(d0, d1, d2, p0, p1, p2):
    h1 = contraction(d0, d1, p0, p1)
    h2 = contraction(d1, d2, p1, p2)
    j, _ = split(d1, p1)
    assert h1 * h2 == sp.zeros(h1.rows, h2.cols)
    assert d0 * h1 + h2 * d1 == sp.eye(d1.cols) - j * p1
    return d1.cols, h1.rank(), p1.rows, h2.rank()


def x_test(a):
    b = add(a, P)
    d0 = matrix_f(b)
    d1 = matrix_x(a)
    d2 = matrix_f(add(a, N))
    return local(d0, d1, d2, zero(d0), proj(a), zero(d2))


def f_test(b):
    a = add(b, N, -1)
    d0 = matrix_x(a)
    d1 = matrix_f(b)
    d2 = matrix_x(add(b, P, -1))
    return local(d0, d1, d2, proj(a), zero(d1), proj(add(b, P, -1)))


def check(limit=20):
    print("order    X dim/im/H/out     F+nu dim/im/H/out")
    full = 0
    for j in range(limit + 1):
        # X weights are nonnegative monomials minus a single output label.
        # F weights have at least two occupied indices. nu is covered too.
        xw = {add(a, e, -1) for a in powers(j) for e in UNITS}
        fw = {b for b in powers(j + 2) if sum(x > 0 for x in b) >= 2}
        x = tuple(map(sum, zip(*(x_test(a) for a in xw), strict=True)))
        f = tuple(map(sum, zip(*(f_test(b) for b in fw), strict=True)))
        dim = comb(j + 4, 4)
        two = 5 * comb(j + 5, 4) - comb(j + 6, 4)
        rank = 3 * dim - comb(j + 3, 4)
        assert x[0] == 5 * dim and x[2:] == (j + 2, rank)
        assert f == (two + dim, rank, 0, two + dim - rank)
        full += x[0] + f[0]
        print(j, *x, "  ", *f)
    print("coordinates", full, "distinct blocks", local.cache_info().currsize)
    print("d^2=0, h^2=0, dh+hd=1-inclusion*restriction, unimodular bases")
    # Exhaust all assignments of Taylor orders and deduce sharp grading bounds.
    # (cost, vector count, largest vector order, largest positive even order)
    states = {(0, 0, -1, -1)}
    for j in range(21):
        cost = 2 * j - 1
        mult = 5 * comb(j + 4, 4)
        new = set()
        for c, v, x, e in states:
            cap = mult if not j else min(mult, (34 - c) // cost)
            for num in range(cap + 1):
                new.add((c + cost * num, v + num, j if num else x, e))
        states = new
    # All remaining even cost can be assigned to one positive even letter.
    states = [(v, x, (34 - c) // 2) for c, v, x, e in states if (34 - c) % 2 == 0]
    assert tuple(map(max, zip(*states, strict=True))) == (34, 20, 19)
    assert {(10 - v) // 2 for v, x, e in states} == set(range(-12, 6))
    print("cost 34: #X<=34, X order<=20, even order<=19, powers -12..5")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()
