"""Evaluate both current variations on independent exact balanced symbols."""

from itertools import permutations
from random import Random

from sympy import Matrix

r = Random(31121)


def cov():
    return tuple(r.randrange(-4, 5) for i in range(5))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def add(*xs):
    return tuple(map(sum, zip(*xs)))


def neg(a):
    return tuple(-x for x in a)


def dual(*xs):
    return tuple(
        int(Matrix([list(x) for x in xs] + [[int(i == j) for i in range(5)]]).det())
        for j in range(5)
    )


def vector(q):
    return dual(q, cov(), cov(), cov())


def cube(*slots):
    (q, X), (p, Y), (u, Z) = slots
    assert add(q, p, u) == (0,) * 5 and dot(q, X) == dot(p, Y) == dot(u, Z) == 0
    return dot(p, X) * dot(u, Y) * dot(q, Z)


def symbols(S, T, x, y):
    p, v = S
    q, w = T
    r, X = x
    s, Y = y
    assert add(p, q, r, s) == (0,) * 5 and dot(r, X) == dot(s, Y) == 0
    D = dot(dual(p, v, q, w), r)
    d, e = dot(p, X), dot(q, X)
    f, g = dot(p, Y), dot(q, Y)
    return D * (d * f + e * g), D * (d * g + e * f)


def var(s, t):
    return (add(s[0], t[0]), dual(*s, *t))


cube_rows = []
quad_rows = []
full = []
for i in range(20):
    S, T = (cov(), cov()), (cov(), cov())
    q = cov()
    p = neg(add(q, S[0], T[0]))
    x, y = (q, vector(q)), (p, vector(p))
    a, b = symbols(S, T, x, y)
    z = var(S, T)
    assert symbols(T, S, x, y) == (a, b) and symbols(S, T, y, x) == (-a, -b)
    v = cube(z, x, y)
    assert cube(x, z, y) == -v and cube(x, y, z) == v
    assert v == -(a + b)
    cube_rows.append([v])
    full.append([a, b])
    t = (S, T, (cov(), cov()), (cov(), cov()))
    p = neg(add(*(s[0] for s in t)))
    y = p, vector(p)
    m = n = 0
    for perm in permutations(range(4)):
        i, j, k, l = perm
        a, b = symbols(t[i], t[j], var(t[k], t[l]), y)
        c, d = symbols(t[i], t[j], y, var(t[k], t[l]))
        m += a - c
        n += b - d
    assert m == -n
    quad_rows.append([m, n])
rank = [Matrix(u).rank() for u in (cube_rows, full, quad_rows)]
print(
    "20 balanced integer tests, ranks of first variation, middle symbols, second variation",
    rank,
)
assert rank == [1, 2, 1]
