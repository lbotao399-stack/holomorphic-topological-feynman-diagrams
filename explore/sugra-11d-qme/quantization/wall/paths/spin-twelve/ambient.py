"""Exterior singleton and projected spinor bounds at determinants twelve and thirteen."""

from collections import Counter
from itertools import product

assert __debug__


def symbols(q):
    for x, b, c in product(range(6), range(11), range(2)):
        rest = q - x - 3 * b - 5 * c
        if rest < 0 or rest % 2:
            continue
        s = rest // 2
        m = x + b + c
        for l in range(max(1, m - 6)):
            L = 2 * s + m + l
            if (m - l) % 2 == 0 or L <= 21:
                continue
            if m - l >= 7:
                assert b + c >= 2 and L <= q + x - b - 3 * c - 7 <= q - 4
                yield "high", (q, x, b, c, s, l, L)
            elif x == l == 0:
                yield "uncut", (q, x, b, c, s, l, L)


def test():
    for q in range(20, 29):
        for name, row in symbols(q):
            q, x, b, c, s, l, _L = row
            if q == 28 and name == "uncut":
                continue
            h = (28 if name == "high" else 27) - q
            p = int(x != 0) + b + c + l
            assert s > 0 and h <= 2 and p <= 5
            print(name, "q x b c s l L", *row, "h", h, "weight at least", 120 - 10 * p)
    assert all(not list(symbols(q)) for q in range(20, 25))
    assert not any(t == "high" for q in range(20, 26) for t, _ in symbols(q))
    assert all(not list(symbols(q)) for q in (21, 22))


def momentum(n, j=5):
    if j == 1:
        yield (n,)
        return
    for k in range(n + 1):
        for t in momentum(n - k, j - 1):
            yield (k,) + t


def action(mask, powers, add):
    for i, a in enumerate(powers):
        if bool(mask & (1 << i)) == add or add and not a:
            continue
        y = list(powers)
        y[i] += -1 if add else 1
        sign = (-1) ** (mask & ((1 << i) - 1)).bit_count()
        yield (mask ^ (1 << i), tuple(y)), sign * (a if add else 1)


def last_level():
    for s in range(11):
        n = 21 - 2 * s
        count = 0
        for mask in range(32):
            x = mask.bit_count()
            if x > n:
                continue
            l = n - x
            assert x - l < 7 and (x - l) % 2
            # Permuting the five directions reduces masks to leading bits.
            if mask != (1 << x) - 1:
                continue
            for v in momentum(l):
                out = Counter()
                for add in (True, False):
                    for w, a in action(mask, v, add):
                        for u, b in action(*w, not add):
                            out[u] += a * b
                assert out == Counter({(mask, v): n})
                count += 1
        print("cycles, Euler numerator, monomials up to mask permutations", s, n, count)


if __name__ == "__main__":
    test()
    last_level()
