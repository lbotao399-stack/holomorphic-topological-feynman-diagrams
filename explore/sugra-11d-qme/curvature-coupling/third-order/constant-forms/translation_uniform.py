"""Exact character and alternation checks for the uniform translation condition."""

from collections import Counter
from itertools import combinations, permutations, product
from functools import cache
import json
from flint import fmpz_mat


def characters():
    """Extract the determinant of GL3, keeping the full SL2 weight character."""
    out = {}
    for z in range(13):
        for a in range(7):
            if (z + a) % 3:
                continue
            k = (z + a) // 3
            c = Counter()
            for wedge in combinations(product((1, -1), range(3)), a):
                h = sum(x for x, _ in wedge)
                v = Counter(y for _, y in wedge)
                for i in range(z + 1):
                    for j in range(z - i + 1):
                        w = (v[0] + i, v[1] + j, v[2] + z - i - j)
                        c[h, w] += 1
            for h in range(-a, a + 1):
                v = 0
                for p in permutations(range(3)):
                    sign = (-1) ** sum(
                        p[i] > p[j] for i, j in combinations(range(3), 2)
                    )
                    v += sign * c[h, tuple(k - i + p[i] for i in range(3))]
                assert v >= 0
                if v:
                    out.setdefault((z, a), []).extend([h] * v)
    assert set(out) == {(z, 3 * k - z) for k in range(3) for z in range(k + 1)}
    assert out[2, 4] == [0]
    return out


@cache
def degree(n):
    cost = 0
    j = 2
    while n:
        take = min(n, j + 1)
        cost += take * j
        n -= take
        j += 1
    return cost


def sample(upper):
    powers = [(i, r - i) for r in range(2, upper + 1) for i in range(r + 1)]
    n = len(powers)
    points = [(x, x ** (upper + 2) + 1) for x in range(1, n)]
    points.append(tuple(-sum(a) for a in zip(*points)))
    value = int(fmpz_mat([[x**i * y**j for i, j in powers] for x, y in points]).det())
    assert value and all(sum(a) == 0 for a in zip(*points))
    return dict(n_prime=n, degree=degree(n), last=points[-1], determinant=str(value))


def main():
    chars = characters()
    quartic = []
    for j in range(6):
        c = Counter(sum(w) for w in combinations(range(-4, 5, 2), j))
        quartic.append(c[0] - c[2])
    assert quartic == [1, 0, 0, 0, 0, 1]
    counts = Counter()
    exceptions = []
    for N, D, s in product(range(7, 23), range(2, 65), range(65)):
        n = N + s
        assert n + s - 7 > -D and N - 14 > -5 * D
        counts["lower_support"] += 1
        for z, a in chars:
            i, r = divmod(2 * a + 3 + 3 * D - z, 3)
            assert not r
            t = n - z
            b = i - a - s
            if b < 0:
                continue
            if b > 0:
                # The smallest bound on a line comes from t-2 additional zeros.
                assert (
                    t - 2 - 2 * (t - 2) + t - 2 + i + (1 - i + D + z) // 2 - min(3, a)
                    > 0
                )
                assert 2 * (t - 1) - 3 * t + 2 * (t - 2 + i) + 1 - i + D + z - a > 0
                counts["positive_fiber"] += 1
                continue
            d, r = divmod(4 * (t - 2 + i) + 5 * (1 - i + D) + z, 2)
            assert not r and d == 4 * t - 2 * N - 4 + (a + z) // 3 + 3 * z
            if d < degree(t):
                counts["alternation"] += 1
                continue
            assert N == 7 and z == 2 and a == 4 and 7 <= t <= 12 and d == degree(t)
            if not quartic[t - 7]:
                counts["quartic"] += 1
                continue
            exceptions.append([N, D, s, n, z, t, d])
    assert exceptions == [[7, 3, 2, 9, 2, 7, 18], [7, 8, 7, 14, 2, 12, 38]]
    return dict(
        characters=[[z, a, v] for (z, a), v in chars.items()],
        quartic=quartic,
        checks=counts,
        remaining=exceptions,
        determinants=[sample(3), sample(4)],
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
