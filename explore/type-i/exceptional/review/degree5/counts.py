"""Transposed GL(5) characters of the closed currents and total derivative resolution."""

from collections import Counter
from itertools import combinations, combinations_with_replacement, permutations
from math import comb


def key(v):
    return sum(32**i * t for i, t in enumerate(v))


SHIFT = sum(32**i for i in range(5))


def jets(r, n, caps):
    # Transposed hook (r,1^d), parity d + r/2 - 1.

    out = {(0, 0): Counter({0: 1})}
    for d in range(min(caps, 4) + 1):
        for v in combinations_with_replacement(range(5), r + d):
            m = comb(len(set(v)) - 1, d)
            if not m:
                continue
            p = sum(32**i for i in v)
            for j in range(n - 1, -1, -1):
                for l in range(caps + 1):
                    if (j, l) not in out:
                        continue
                    u = out[j, l]
                    for a in range(1, n - j + 1):
                        z = l + d * a
                        if z > caps:
                            break
                        mul = (
                            comb(m + a - 1, a)
                            if (d + r // 2 - 1) % 2 == 0
                            else comb(m, a)
                        )
                        if not mul:
                            break
                        q = p * a
                        t = out.setdefault((j + a, z), Counter())
                        for x, k in u.items():
                            if (x + q + 6 * SHIFT) & (16 * SHIFT) == 0:
                                t[x + q] += k * mul
    return [out.get((n, l), Counter()) for l in range(caps + 1)]


def count(n, m):
    degree = 25 - 2 * n - 4 * m
    X = jets(2, n, degree)
    Y = jets(4, m, degree)
    counts = []
    for h in range(6):
        # Complement of the transposed Koszul letter Sym^h inside the rectangle.
        top = (5, 5, 5, 5, 5 - h)
        total = 0
        for p in permutations(range(5)):
            w = [top[i] + p[i] - i for i in range(5)]
            if min(w) < 0:
                continue
            signal = key(w)
            s = (-1) ** sum(i > j for i, j in combinations(p, 2))
            for j in range(degree - h + 1):
                a, b = X[j], Y[degree - h - j]
                if len(a) > len(b):
                    a, b = b, a
                total += s * sum(c * b.get(signal - x, 0) for x, c in a.items())
        assert total >= 0
        counts.append(total)
    result = sum((-1) ** h * t for h, t in enumerate(counts))
    print(2 * n + 3 * m, n, m, counts, result, flush=True)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for r, m, expected in [(2, 3, 3), (4, 2, 70), (6, 1, 227), (0, 5, 2)]:
        assert count(r, m) == expected
