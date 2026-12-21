"""Signed E8 and two-copy invariant counts for positive five-minor products."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import factorial, prod


def roots():
    r = []
    for i, j in combinations(range(8), 2):
        for a, b in product((-2, 2), repeat=2):
            row = [0] * 8
            row[i], row[j] = a, b
            r.append(tuple(row))
    r.extend(p for p in product((-1, 1), repeat=8) if prod(p) == 1)
    assert len(set(r)) == 240
    simple = [(1, -1, -1, -1, -1, -1, -1, 1), (2, 2, 0, 0, 0, 0, 0, 0)]
    for i in range(6):
        row = [0] * 8
        row[i], row[i + 1] = -2, 2
        simple.append(tuple(row))

    def dyn(x):
        return tuple(sum(a * b for a, b in zip(x, y)) // 4 for y in simple)

    return tuple(map(dyn, r)), tuple(map(dyn, simple))


ROOTS, CARTAN = roots()
RHO = (1,) * 8


@cache
def dominant(weight):
    l = weight
    sign = 1
    while True:
        idx = None
        for i, x in enumerate(l):
            if x == 0:
                return None, 0
            if x < 0:
                idx = i
                break
        if idx is None:
            return l, sign
        sign *= -1
        x = l[idx]
        l = tuple(u - x * v for u, v in zip(l, CARTAN[idx]))


@cache
def tensor(ls):
    """Multiply Adams characters by Weyl straightening with rho included."""
    if not ls:
        return {RHO: 1}
    d = Counter()
    i = ls[-1]
    for w, m in tensor(ls[:-1]).items():
        d[w] += 8 * m
        for root in ROOTS:
            v, s = dominant(tuple(x + i * y for x, y in zip(w, root)))
            if s:
                d[v] += s * m
    return {w: x for w, x in d.items() if x}


@cache
def trace(ls):
    """Inner product split at a near-half weight. All E8 irreps are self-dual."""
    cut = min(range(len(ls) + 1), key=lambda i: abs(sum(ls[:i]) - sum(ls[i:])))
    a, b = tensor(ls[:cut]), tensor(ls[cut:])
    return sum(x * b.get(w, 0) for w, x in a.items())


def parts(n, lo=1):
    if n == 0:
        yield ()
    else:
        for i in range(lo, n + 1):
            for part in parts(n - i, i):
                yield (i, *part)


def subparts(ls):
    for mask in range(1 << len(ls)):
        yield (
            tuple(x for i, x in enumerate(ls) if mask & (1 << i)),
            tuple(x for i, x in enumerate(ls) if not mask & (1 << i)),
        )


@cache
def trace2(ls):
    return sum(trace(a) * trace(b) for a, b in subparts(ls))


def sign(ls):
    return (-1) ** (sum(ls) - len(ls))


def denominator(ls):
    return prod(factorial(k) * i**k for i, k in Counter(ls).items())


@cache
def kin(ls):
    """Jacobi-Trudi on the standard representation after total conservation."""
    if sum(ls) <= 5:
        return 0
    e = [1] + [0] * 6
    for i in ls:
        e = [x - ((-1) ** i * e[j - i] if j >= i else 0) for j, x in enumerate(e)]
    for j in range(1, 7):
        e[j] -= e[j - 1]
    return e[5] ** 2 - e[4] * e[6]


@cache
def positive(ls):
    return sum((-1) ** len(b) * kin(a) for a, b in subparts(ls))


def dimension(n, colour=trace, geometry=positive):
    return sum(F(sign(p) * colour(p) * geometry(p), denominator(p)) for p in parts(n))


def main():
    expected = [(0, 1), (3, 12), (5, 18), (2, 8), (0, 2)]
    assert tensor((1,)) == {(1, 1, 1, 1, 1, 1, 1, 2): 1}
    assert trace((1,) * 8) == 2674
    print("cycle lengths, E8 invariant trace, positive determinant trace, sign")
    for ls in parts(8):
        print(ls, trace(ls), positive(ls), sign(ls))
    print(
        "arity, unrestricted momentum dimension, positive momentum dimension, E8 and E8+E8 positive invariant dimensions"
    )
    for n in range(6, 11):
        one = dimension(n, trace)
        two = dimension(n, trace2)
        assert (one, two) == expected[n - 6]
        print(n, kin((1,) * n), positive((1,) * n), one, two)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
