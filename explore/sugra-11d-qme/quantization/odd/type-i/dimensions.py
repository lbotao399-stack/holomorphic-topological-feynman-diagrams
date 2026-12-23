"""Integrated dimensions of the five complexes in comparison.md."""

from collections import Counter
from itertools import combinations
from math import comb
from pathlib import Path
import os
import sys

root = Path(os.environ.get("Q", Path(__file__).resolve().parents[2]))
sys.path.insert(
    0, str(root.parent / "curvature-coupling/third-order/uniqueness/weight25")
)
from rows import add, dual, factor, mul, powers


def calculate(n=17):
    assert __debug__
    assert n > 4 + 8 + 2 and all(n % j for j in range(2, n))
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

        def fold(letter, mmax, odd):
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

        x = {j: add(mul(H[j + 1], dual(H[1])), H[j], -1) for j in range(11)}
        f = {j: add(mul(H[j + 1], H[1]), H[j + 2], -1) for j in range(11)}
        g = {j: H[j + 1] for j in range(11)}
        vector = fold(x, 6, True)
        del x[0]
        strict = fold(x, 8, True)
        form = fold(f, 4, True)
        current = fold(f, 4, False)
        pair = fold(g, 2, True)
        cubic = fold(g, 3, False)
        trace = fold({j: v for (a, j), v in pair.items() if a == 2}, 2, False)
        for sector, slots, k, lengths in [
            ("strict", current, 0, (6, 7, 8)),
            ("pair", pair, 2, (6, 7, 8)),
            ("current", current, 1, (6, 7, 8)),
            ("cubic", cubic, 3, (6, 7, 8)),
            ("trace", trace, 2, (6, 7, 8)),
            *[("ideal", current, t, (7, 8, 9)) for t in (2, 3, 4)],
        ]:
            q = {"strict": 0, "cubic": 3, "pair": 2, "trace": 4}.get(sector, 2 * k)
            v = strict if sector == "strict" else vector
            for length in lengths:
                for r in range(1 if sector == "strict" else min(4, length - q) + 1):
                    h = length - r - q
                    w = 10 - q - 2 * r
                    for i in range(w + 1):
                        y = [0] * n
                        for j in range(i + 1):
                            if (r, j) in form and (k, i - j) in slots:
                                y = add(y, mul(form[r, j], slots[k, i - j]))
                        if not any(y):
                            continue
                        for j in range(min(5, w - i) + 1):
                            if (h, w - i - j) not in v:
                                continue
                            val = mul(mul(weights[j], y), v[h, w - i - j])[0]
                            counts[sector, length, h, r, k, j] += len(orbit) * val
    assert len(seen) * n == comb(n, 5)
    result = Counter()
    for (*key, j), v in counts.items():
        a, rem = divmod(v, (n - 1) * n**3)
        assert not rem and a >= 0
        result[tuple(key)] += (-1) ** j * a
    for (s, l, h, r, k), v in list(result.items()):
        if s == "pair":
            result["quotient", l, h, r, k] = v - result["current", l, h, r, 1]
    for s, lengths in (
        ("strict", (6, 7, 8)),
        ("ideal", (7, 8, 9)),
        ("quotient", (6, 7, 8)),
        ("cubic", (6, 7, 8)),
        ("trace", (6, 7, 8)),
    ):
        for l in lengths:
            dims = {
                (h, r, k): v
                for (t, m, h, r, k), v in sorted(result.items())
                if s == t and m == l and v
            }
            print(s, l, sum(dims.values()), dims)
    for s, l, expected in (
        ("strict", 7, 55),
        ("ideal", 8, 318),
        ("quotient", 7, 447),
        ("cubic", 7, 217),
        ("trace", 7, 83),
    ):
        assert (
            sum(v for (t, m, _, _, _), v in result.items() if s == t and m == l)
            == expected
        )


if __name__ == "__main__":
    calculate()
