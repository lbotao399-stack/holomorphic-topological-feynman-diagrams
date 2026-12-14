"""Jet loads, fan endpoints and exact Pauli contractions at arbitrary cochain type."""

from functools import cache
from itertools import permutations, product
from fractions import Fraction as F
from math import comb, factorial as fac, prod
import json


def cases(k, m):
    if m == 1:
        yield k,
    else:
        for j in range(k + 1):
            for v in cases(k - j, m - 1):
                yield (j,) + v


def loads(n, d):
    r = (d + n + 1) // 2
    cnt = over = 0
    # U,V in the same triple. S is the remaining member and X,Y a spare pair.
    for u, v, s, x, y in cases(d, 5):
        if max(u, v, s, x, y) > r:
            continue
        a, b = max(0, n + u - r), max(0, n + v - r)
        assert a + b <= n
        for l, k in product(range(a + 1), range(b + 1)):
            h = a + b - l - k
            for i in range(h + 1):
                cnt += 1
                S = s + l + k
                X = x + i
                Y = y + h - i
                U = u + n - a
                V = v + n - b
                assert U <= r and V <= r and X + Y <= 2 * r
                if S <= r:
                    continue
                over += 1
                assert X <= r and Y <= r and S + Y <= 2 * r
                assert S - r <= min(l, k, r - X)
    return cnt, over


def rise(a, k):
    return prod(range(a, a + k))


def edges(n, d):
    # p1 and pm from the first endpoint. Integrate backward along actual merges.
    # On the first basis vector pm's complementary moments are not needed.
    base = [F(fac(k) * fac(n + 1), fac(n + k + 1)) for k in range(d + 1)]
    last = base[:]
    first = [
        sum((-1) ** j * comb(k, j) * base[j] for j in range(k + 1))
        for k in range(d + 1)
    ]
    for j in range(n - 1, 0, -1):
        # first=(1-a)+a(1-b)inner, a~Beta(n-j+1,1), b~Beta(2,j)
        u = n - j + 1
        first = [
            sum(
                comb(k, l)
                * F(u * fac(u + l - 1) * fac(k - l), fac(u + k))
                * F(rise(j, l), rise(j + 2, l))
                * first[l]
                for l in range(k + 1)
            )
            for k in range(d + 1)
        ]
        last = [F(u, u + k) * last[k] for k in range(d + 1)]
    for k in range(d + 1):
        assert first[k] == F(rise(2, k), rise(n + 2, k))
        assert last[k] == F(fac(k) * rise(2, k), rise(n + 1, k) * rise(n + 2, k))
    return first, last


def endpoint(n, d):
    first, last = edges(n, d)
    ans = []
    for k in range(d + 1):
        w = sum(comb(k, j) * (-1) ** j * last[j] for j in range(k + 1))
        assert w > 0 and (first[k] > last[k] or not k)
        ans.append(w * F(fac(n + k), fac(k) * fac(n) * fac(n + 1)))
    return [str(ans[i]) for i in (0, 1, 3, 7, d)]


def eps(i, j, k):
    return (j - i) * (k - j) * (k - i) // 2


def chain(inds):
    # (ad ... ad)_{12}, with one i removed from each bracket.
    col = 1
    sign = 1
    for a in reversed(inds):
        if a == col:
            return 0
        k = 3 - col - a
        sign *= eps(a, col, k)
        col = k
    return sign if col == 0 else 0


@cache
def delta(words):
    # Enumerate all paired color assignments, changing each Kronecker contraction
    # into an explicit sum from 1 to 3.
    singles = max(words) + 1
    ans = 0
    for assignment in product(range(3), repeat=singles):
        sign = 1
        if len(words) % 2 == 0:
            sign = eps(assignment[0], assignment[1], 2)
        elif assignment[0] != 2:
            continue
        if sign:
            ans += sign * chain(tuple(assignment[i] for i in words))
    return ans


def color(n):
    m = n + 1
    if n % 2:
        # One distinguished jet, one second beta color, pairs on the other legs.
        rest = (1,) + tuple(2 + j // 2 for j in range(m - 2))
        v = []
        for i in range(m):
            val = sum(delta(w[:i] + (0,) + w[i:]) for w in permutations(rest))
            v.append(F((-1) ** (m // 2) * val, fac(m - 1)))
        assert v == [F(m + 1, 3)] + [0] * (m - 2) + [-F(m + 1, 3)]
    else:
        tags = (0,) + tuple(1 + j // 2 for j in range(m - 1))
        val = sum(delta(w) for w in permutations(tags))
        # Report after division by -i.
        v = [F((-1) ** ((m + 1) // 2) * val, fac(m))]
        assert v == [F(m + 2, 3)]
    return [n, list(map(str, v))]


if __name__ == "__main__":
    checks = [loads(n, d) for n in range(2, 19, 2) for d in range(15)]
    print(
        json.dumps(
            dict(
                loads=[sum(v) for v in zip(*checks)],
                moments=[endpoint(n, 25) for n in range(1, 17)],
                colors=[color(n) for n in range(2, 9)],
            ),
            indent=1,
        )
    )
