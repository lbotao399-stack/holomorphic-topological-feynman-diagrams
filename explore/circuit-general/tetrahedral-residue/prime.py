"""Integer modular tests and counts of the nonzero coefficients at prime powers."""

from collections import Counter
from itertools import combinations, permutations, product
from math import factorial as fac, prod
from pathlib import Path
import json
from flint import fmpz_mpoly_ctx
from tetrahedron import population


def determinant():
    # The six surviving entries are the two rows, not the six cut lengths.
    u, v, w, r, s, t = fmpz_mpoly_ctx.get(tuple("uvwrst")).gens()
    mat = [
        [0, 1, u, v, w],
        [1, 0, r, s, t],
        [u, r, 0, 1, 1],
        [v, s, 1, 0, 1],
        [w, t, 1, 1, 0],
    ]
    raw = sum(
        (-1) ** sum(p[i] > p[j] for i, j in combinations(range(5), 2))
        * prod(mat[i][p[i]] for i in range(5))
        for p in permutations(range(5))
    )
    assert not raw % 2
    return -raw // 2


def digit_counts(h):
    # Multiplicities for comparing two disjoint digits with h.
    dist = Counter()
    for a in range(2 * h + 1):
        for b in range(min(2 * h, 3 * h - a) + 1):
            s = 3 * h - a - b
            terms = sum(
                max(0, s + 1 - 2 * max(k, h - b)) * max(0, s + 1 - 2 * max(k, h - a))
                for k in range(s // 2 + 1)
            )
            dist[(int(a > h) - int(a < h), int(b > h) - int(b < h))] += terms
    return dist


def count(dist, exponent):
    current = Counter({(0, 0): 1})
    for _ in range(exponent):
        result = Counter()
        for (a, b), v in current.items():
            for (i, j), w in dist.items():
                result[i or a, j or b] += v * w
        current = result
    return (
        sum(current.values())
        - 10 * sum(v for (i, j), v in current.items() if i == 1)
        + 15 * current[1, 1]
    )


def odd(k):
    return prod(range(1, 2 * k, 2))


def inspect(n, poly):
    mod = 2 * n + 1
    hist = Counter()
    admitted = heavy = 0
    for index, value in poly.terms():
        a, b = tuple(map(int, index[:3])), tuple(map(int, index[3:]))
        p = sum(a)
        c = tuple(p - x - y for x, y in zip(a, b))
        assert sum(b) == sum(c) == p
        labels = (2 * n - p, *a, *b, *(n - i for i in c))
        assert min(labels) >= 0
        admitted += int(max(labels) <= n)
        left = (2**p) * int(value) * prod(map(fac, a + b))
        right = fac(p)
        for i in c:
            if i < 0:
                heavy += 1
                left *= (-1) ** (-i) * odd(-i)
            else:
                right *= odd(i)
        assert (left - right) % mod == 0
        x, y = labels[0], labels[-1]
        hist[(x > n) - (x < n), (y > n) - (y < n)] += 1
    expected = digit_counts(n)
    assert not (hist - expected) and admitted == population(n)
    assert any(mod % q == 0 for q in range(2, mod)) or hist == expected
    return dict(
        n=n,
        tested=sum(hist.values()),
        missing=sum(expected.values()) - sum(hist.values()),
        admissible=admitted,
        negative_index=heavy,
    )


def verify_power(n, prime, s, poly):
    assert 2 * n + 1 == prime**s
    total = good = 0
    for index, value in poly.terms():
        a, b = tuple(map(int, index[:3])), tuple(map(int, index[3:]))
        p = sum(a)
        # Edge order 01 02 03 04 12 13 14 23 24 34.
        m = (2 * n - p, *a, *b, *(n - p + x + y for x, y in zip(a[::-1], b[::-1])))
        digit = True
        for power in range(s):
            row = [0] * 5
            for (i, j), x in zip(combinations(range(5), 2), m):
                z = x // prime**power % prime
                row[i] += z
                row[j] += z
            digit &= row == [prime - 1] * 5
        assert digit == (int(value) % prime != 0)
        if max(m) <= n:
            total += 1
            good += digit
    assert total == population(n) and good == count(digit_counts(prime // 2), s)


def main():
    f = determinant()
    checks = []
    for n in range(1, 11):
        poly = f**n
        checks.append(inspect(n, poly))
        if n == 4:
            verify_power(n, 3, 2, poly)
    powers = []
    for prime in [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 101]:
        h = prime // 2
        dist = digit_counts(h)
        assert count(dist, 1) == population(h)
        for s in [1, 2, 3, 4, 5, 10]:
            n = (prime**s - 1) // 2
            powers.append(
                dict(
                    prime=prime,
                    s=s,
                    q=n + 2,
                    units=count(dist, s),
                    admissible=population(n),
                )
            )
    tested = 0
    for r in json.loads(Path(__file__).with_name("tetrahedron.json").read_text())[
        "orbits"
    ]:
        modulus = 2 * r["q"] - 3
        if modulus > 1 and all(modulus % j for j in range(2, modulus)):
            assert not r["zeros"]
            tested += r["labelled"]
    print(
        json.dumps(
            dict(checks=checks, prime_admissible=tested, powers=powers), indent=1
        )
    )


if __name__ == "__main__":
    main()
