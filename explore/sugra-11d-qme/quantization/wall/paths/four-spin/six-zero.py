"""Signed generic sections at zero momentum, allowing arbitrary extensions along split lines."""

from functools import cache
from itertools import combinations_with_replacement, permutations
from math import prod
from pathlib import Path
from runpy import run_path

assert __debug__
global_data = run_path(str(Path(__file__).with_name("six-global.py")))
rotations = global_data["G"]
parts = global_data["parts"]
assert sum(count for count, *_ in rotations) == 46080
perms = [
    (p, (-1) ** sum(i > j for u, i in enumerate(p) for j in p[u + 1 :]))
    for p in permutations(range(3))
]


@cache
def rows(longer):
    if not longer:
        return {(0, 0, 0)}
    res = set()
    for x in rows(longer[:-1]):
        for i, j in combinations_with_replacement(range(3), 2):
            y = tuple(z + (i == slot) + (j == slot) for slot, z in enumerate(x))
            if sorted(y, reverse=True) != list(y):
                continue
            if longer[-1] % 2:
                if y[1] > x[0] or y[2] > x[1]:
                    continue
            elif i == j:
                continue
            res.add(y)
    return res


def record(prime, gen):
    global_data["configure"](prime, gen)
    root = pow(gen, (prime - 1) // 960, prime)

    @cache
    def sym(angles):
        h = [1] + [0] * 40
        for x in angles:
            r = pow(root, -x, prime)
            for i in range(1, len(h)):
                h[i] = (h[i] + r * h[i - 1]) % prime
        return h

    @cache
    def multiplicity(b, lam):
        i, j, k = lam
        d = 8 * b - 20 + j + k
        if d < 0:
            return 0
        # Borel-Weil on P(U), with a polynomial Schur character on U*.
        q = (d + i - k, i - k, j - k)
        assert q[0] <= 30 and 33**6 < 1002241 * 1003201
        total = 0
        for count, sign, V, _ in rotations:
            h = sym(V)
            schur = sum(
                s
                * prod(h[a] if (a := q[t] + c - t) >= 0 else 0 for t, c in enumerate(p))
                for p, s in perms
            )
            total += count * (sign ** (b + 1)) * schur
        return total * pow(46080, -1, prime) % prime

    def fmt(x):
        return "".join(map(str, x)) or "-"

    report = []
    for n in range(7, 12):
        count = 0
        for b in range(6):
            for t in parts(n - b, 5):
                if 1 in t:
                    continue
                for lam in sorted(rows(t)):
                    count += 1
                    m = multiplicity(b, lam)
                    if not m:
                        continue
                    width = int(b > 0) + len(t)
                    if n == 7:
                        raise AssertionError
                    if n == 8:
                        assert width <= 3
                    if n == 9 and width >= 4:
                        assert (b, t, lam) == (3, (2, 2, 2), (2, 2, 2))
                    if n >= 10:
                        assert width < 5
                    report.append((n, b, fmt(t), fmt(lam), m, width))
        report.append((n, "tested", count))
    return report


if __name__ == "__main__":
    result = record(1002241, 17)
    assert result == record(1003201, 7)
    print("open singletons longer species multiplicity spatial-width-bound")
    for row in result:
        print(*row)
