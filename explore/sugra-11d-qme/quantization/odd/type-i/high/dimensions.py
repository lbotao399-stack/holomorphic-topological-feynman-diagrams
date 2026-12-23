"""Dimensions for the coupled current and noncurrent wave calculation."""

import sys
from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path

root = Path(__file__).resolve().parents[3]
sys.path.insert(
    0, str(root.parent / "curvature-coupling/third-order/uniqueness/weight25")
)
from rows import add, dual, factor, mul, powers


def calculate(n=17):
    assert __debug__
    assert n > 4 + 3 + 3 and all(n % j for j in range(2, n))
    seen = set()
    counts = Counter()
    for z in combinations(range(n), 5):
        if sum(z) % n or z in seen:
            continue
        orbit = {tuple(sorted(i * k % n for i in z)) for k in range(1, n)}
        seen.update(orbit)
        exterior = powers(n, 5, z, True)
        H = powers(n, 12, z)
        weights = [mul(factor(n, z), v) for v in exterior]

        def fold(letter, mmax, odd, H=H):
            # Newton identities, with jet excess as additional grading.
            p = {(0, 0): H[0]}
            for m in range(1, mmax + 1):
                for j in range(11):
                    row = [0] * n
                    for k in range(1, m + 1):
                        for i in range(j // k + 1):
                            if i not in letter or (m - k, j - k * i) not in p:
                                continue
                            v = [0] * n
                            for a, b in enumerate(letter[i]):
                                v[k * a % n] += b
                            row = add(
                                row,
                                mul(v, p[m - k, j - k * i]),
                                -1 if odd and k % 2 == 0 else 1,
                            )
                    assert all(x >= 0 and x % m == 0 for x in row)
                    if any(row):
                        p[m, j] = [x // m for x in row]
            return p

        g = {j: H[j + 1] for j in range(11)}
        f = {j: add(mul(H[j + 1], H[1]), H[j + 2], -1) for j in range(11)}
        pair = fold(g, 2, True)
        forms = fold(f, 7, True)
        current = fold(f, 1, False)
        for cutoff in (0, 2):
            x = {
                j: add(
                    mul(H[j + cutoff], dual(H[1])),
                    H[j + cutoff - 1] if j + cutoff else [0] * n,
                    -1,
                )
                for j in range(10)
            }
            X = fold(x, 3, True)
            configurations = (
                [(2, 0, 4), (2, 1, 3)]
                if cutoff == 0
                else [
                    (2, 1, 3),
                    (2, 2, 3),
                    (3, 0, 6),
                    (3, 1, 5),
                    (3, 2, 4),
                    (3, 1, 6),
                    (3, 2, 5),
                    (3, 3, 4),
                ]
            )
            for N, h, r in configurations:
                w = 5 * N + h - 2 * r - 2 - cutoff * h
                assert 0 <= w <= 9
                for space, slots, t, b in [
                    ("pair", pair, 2, r),
                    ("current", current, 1, r),
                    ("alternate", current, 0, r + 1),
                ]:
                    for i in range(w + 1):
                        y = [0] * n
                        for j in range(i + 1):
                            if (t, j) in slots and (b, i - j) in forms:
                                y = add(y, mul(slots[t, j], forms[b, i - j]))
                        if not any(y):
                            continue
                        for j in range(min(5, w - i) + 1):
                            if (h, w - i - j) not in X:
                                continue
                            val = mul(mul(weights[j], y), X[h, w - i - j])[0]
                            counts[cutoff, N, h, r, space, j] += len(orbit) * val
    assert len(seen) * n == comb(n, 5)
    result = Counter()
    for (*key, j), v in counts.items():
        a, rem = divmod(v, (n - 1) * n**3)
        assert not rem and a >= 0
        result[tuple(key)] += (-1) ** j * a
    for key in sorted({k[:4] for k in result}):
        p, c, a = [result[key + (s,)] for s in ("pair", "current", "alternate")]
        print(*key, "pair", p, "current", c, "alternate", a, "quotients", p - c, p - a)
    return result


if __name__ == "__main__":
    calculate()
