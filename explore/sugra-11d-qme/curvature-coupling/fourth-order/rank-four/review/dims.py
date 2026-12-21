"""Balance and delete the constant and linear letters by exterior powers."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import factorial, prod


@cache
def partitions(n, m=1):
    if not n:
        return ((),)
    return tuple((a,) + q for a in range(m, n + 1) for q in partitions(n - a, a))


def z(r):
    return prod(k**v * factorial(v) for k, v in Counter(r).items())


@cache
def h(n, r):
    if n < 0:
        return 0
    if not r:
        return int(not n)
    return h(n - r[0], r) + h(n, r[1:])


perm = list(permutations(range(4)))
parity = [(-1) ** sum(x > y for j, x in enumerate(q) for y in q[j + 1 :]) for q in perm]


def dim(n, m, removed, balance):
    def entry(i, j):
        u = m - int(i + removed >= 4) - i + j
        return h(u, r) - balance * h(u - 1, r)

    ans = F(0)
    for r in partitions(n):
        mat = [[entry(i, j) for j in range(4)] for i in range(4)]
        ans += F(
            sum(
                s * prod(row[j] for row, j in zip(mat, q)) for s, q in zip(parity, perm)
            ),
            z(r),
        )
    assert ans.denominator == 1
    return int(ans)


for n in (7, 9, 11):
    m = n - 3
    print("n", n, "full", dim(n, m, 0, 1))
    for balance in (0, 1):
        D = [
            (-1) ** (a + b) * dim(n - a - b, m, b, balance)
            for a in (0, 1)
            for b in range(5)
        ]
        print("balance", balance, "multiplicities", D, "sum", sum(D))
