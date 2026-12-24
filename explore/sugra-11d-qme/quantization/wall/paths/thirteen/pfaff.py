"""Young seminormal and Pfaffian coefficients for the two new three-mark projections."""

from collections import Counter
from functools import cache
from itertools import combinations, pairwise
from math import factorial, prod

mod = 1009
F = (13, 11, 10, 10, 10, 10, 10, 10)


def paired(a):
    return tuple(x for x in a for _ in range(2))


def placements(L, U, blocks):
    if not blocks:
        if L == U:
            yield ()
        return
    for rows in combinations(range(len(L)), 4):
        M = tuple(x + (i in rows) for i, x in enumerate(L))
        if any(x < y for x, y in pairwise(M)) or any(x > y for x, y in zip(M, U)):
            continue
        for more in placements(M, U, blocks - 1):
            yield (rows,) + more


def swaps(v, i):
    z = {}
    for T, x in v.items():
        k = T[i + 1] - T[i]
        a = pow(k, -1, mod)
        z[T] = (z.get(T, 0) + a * x) % mod
        if abs(k) != 1:
            R = T[:i] + (T[i + 1], T[i]) + T[i + 2 :]
            z[R] = (z.get(R, 0) + (1 + a) * x) % mod
    return {T: x for T, x in z.items() if x}


def move(v, h, a, b):
    # Exchange adjacent blocks of width h beginning at index a+h*b.
    j = a + h * b
    for r in range(h):
        for i in range(j + h + r - 1, j + r - 1, -1):
            v = swaps(v, i)
    return v


def alternate(v, h, a, n):
    for m in range(1, n):
        z = v.copy()
        for i in reversed(range(m)):
            v = move(v, h, a, i)
            sign = (-1) ** (m - i)
            for T, x in v.items():
                z[T] = (z.get(T, 0) + sign * x) % mod
        v = {T: x for T, x in z.items() if x}
    return v


def check(a, p):
    L, U = paired(p), paired(a)
    (b,) = placements(L, U, 1)
    for c in placements(U, F, 2):
        path = tuple(i for block in b + c for i in block)
        T = tuple(L[i] + path[:j].count(i) - i for j, i in enumerate(path))
        v = {T: 1}
        for j in range(3):
            v = alternate(v, 1, j * 4, 4)
        w = alternate(v, 4, 4, 2)
        z = alternate(v, 4, 0, 3)
        if z:
            assert w
            assert all(
                move(z, 4, 0, j) == {k: (-q) % mod for k, q in z.items()}
                for j in (0, 1)
            )
            return b + c, T, z.get(T, 0)
    raise ArithmeticError((a, p))


@cache
def pfaff(S):
    if not S:
        return {(): 1}
    out = Counter()
    for j in range(1, len(S)):
        for x, c in pfaff(S[1:j] + S[j + 1 :]).items():
            out[((S[0], S[j]),) + x] += (-1) ** (j - 1) * c
    return out


def times(A, B):
    z = Counter()
    for x, c in A.items():
        for y, d in B.items():
            z[tuple(sorted(x + y))] += c * d
    return z


def highest(a):
    f = {(): 1}
    for i, (x, y) in enumerate(zip(a, a[1:] + (0,))):
        for _ in range(x - y):
            f = times(f, pfaff(tuple(range(2 * i + 2))))
    return f


def pairing(a, p):
    b = p[-1]
    A = highest(tuple(x - b for x in a))
    P = highest(tuple(x - b for x in p))
    D = tuple(i for i, (x, y) in enumerate(zip(paired(a), paired(p))) if x > y)
    B = times(P, pfaff(D))
    return sum(
        A.get(k, 0) * x * prod(factorial(t) for t in Counter(k).values())
        for k, x in B.items()
    )


if __name__ == "__main__":
    for a, p, value, entry in [
        ((11, 10, 9, 8), (10, 10, 9, 7), 11200, 367),
        ((11, 9, 9, 9), (10, 9, 9, 8), 54, 832),
    ]:
        assert pairing(a, p) == value
        rows, contents, z = check(a, p)
        assert z == entry
        print("pairing", a, p, value)
        print("block rows", rows, "contents", contents, "coefficient", z, "mod", mod)
