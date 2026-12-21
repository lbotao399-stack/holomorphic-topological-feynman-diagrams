"""Exact coefficients of the reflection-even cyclic traces and the (10,4) projection."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, prod

if not __debug__:
    raise RuntimeError("Enable assertions")


def kum(n):
    return F(1, factorial(n) * 2**n) if n % 2 == 0 else F(0)


# Compare coefficients in cosh' = cosh * (log cosh)'.
a = [F(0)]
for n in range(1, 15):
    a.append(kum(n) - sum((i * a[i] * kum(n - i) for i in range(1, n)), F(0)) / n)
even = [16 - 2 ** (n - 1) + 64 * factorial(n) * a[n] for n in range(2, 15, 2)]
assert even == [30, 0, 0, -180, 0, -7560, 79200]
print("individual trace coefficients", list(map(int, even)))
sq = F(comb(8, 4), 2) + 128 * factorial(8) * (a[4] / 2) ** 2 / 2
pf = F(128 * factorial(8), 2**8)
assert sq == F(105, 2) and pf == 20160
print("eighth trace square coefficient", sq, "Pfaffian coefficient", pf)
ee = 8 * even[3] * 8 * sq
oo = -(pf**2) / (2 * 5 * 2 * 4)
assert ee == -604800 and oo == -5080320
print("two even products and two odd products", ee, oo)


def falling(d, h):
    return factorial(d) // factorial(d - h)


def project(j):
    r = j - 3
    return (
        (-1) ** r
        * comb(4, r)
        * falling(10 - j, 4 - r)
        * falling(j, r)
        * factorial(r)
        * factorial(4 - r)
    )


p = [project(j) for j in (3, 7, 5)]
total = (p[0] + p[1]) * ee + p[2] * oo
print("fourth transvectant", p, total)
assert total == -73156608000

# Independent root restriction of the gradient pairing on a rank-eight Cartan.
roots = []
for i, j in combinations(range(8), 2):
    for s, t in product([-2, 2], repeat=2):
        v = [0] * 8
        v[i], v[j] = s, t
        roots.append(tuple(v))
roots.extend(r for r in product([-1, 1], repeat=8) if prod(r) == 1)
assert len(set(roots)) == 240


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def flip(x):
    return (-x[0], *x[1:])


def grad(x):
    return tuple(
        sum(F(8 * dot(r, x) ** 7 * r[i], 2**8) for r in roots) for i in range(8)
    )


# Scalar coefficient of t_a[t] t_b[t] with a+b=8 in the adjoint polynomial.
def double(u, v):
    return (F(comb(8, u)) + 128 * factorial(8) * (a[u] / 2) * (a[v] / 2)) / (
        2 if u == v else 1
    )


def power(x, n):
    return 2 * sum(t**n for t in x)


def split(x):
    t2, t4, t6 = [power(x, j) for j in [2, 4, 6]]
    c62, c44 = double(6, 2), double(4, 4)
    c422 = 128 * factorial(8) * (a[4] / 2) * (a[2] / 2) ** 2 / 2
    c2222 = 128 * factorial(8) * (a[2] / 2) ** 4 / factorial(4)
    dy2 = c62 * t6 + 2 * c422 * t4 * t2 + 4 * c2222 * t2**3
    dy4 = 2 * c44 * t4 + c422 * t2**2
    dy6 = c62 * t2
    g = tuple(
        4 * dy2 * t + 8 * dy4 * t**3 + 12 * dy6 * t**5 + 16 * even[3] * t**7 for t in x
    )
    h = tuple(pf * prod(x[:j] + x[j + 1 :]) for j in range(8))
    assert g == tuple((v + w) / 2 for v, w in zip(grad(x), flip(grad(flip(x)))))
    assert h == tuple((v - w) / 2 for v, w in zip(grad(x), flip(grad(flip(x)))))
    return g, h


for z in [(1, 2, 3, 4, 5, 6, 7, 8), (1, -2, -5, 3, 9, 2, 1, 0)]:
    split(z)
print("signed root gradients verified")
