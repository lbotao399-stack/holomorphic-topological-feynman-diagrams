"""Mixed moment checks on the diamond family via endpoint power means."""

from collections import Counter
from functools import cache
from fractions import Fraction as F
from math import factorial as f, comb, prod
from hashlib import sha256
import json, sys
from pathlib import Path

sys.path.insert(
    0,
    str(Path(__file__).resolve().parents[2] / "explore/circuit-general/source-support"),
)
import diamonds


@cache
def simplex(m, q):
    return F(f(q + 1), f(q + 2 * m + 1))


@cache
def interval(a, b):
    return F(f(a) * f(b + 1), f(a + b + 2))


@cache
def remote(m, n):
    # Integral of power n of the sum of s_j t_j, over m remote blocks.
    if m == 0:
        return int(n == 0)
    return sum(
        comb(n, j) * F(1, (j + 1) * (j + 2)) * remote(m - 1, n - j)
        for j in range(1, n + 1, 2)
    )


@cache
def mean(m, k, n, j, e):
    l = k + n - j
    if e == 1:
        return (
            interval(0, k + n) * sum(simplex(m, l + h) for h in range(j + 1)) / (j + 1)
        )
    if e == 4:
        return (
            interval(0, 0)
            * sum((-1) ** h * comb(j, h) * simplex(m, l + h) for h in range(j + 1))
            / (j + 1)
        )
    assert e in (2, 3)
    return sum(
        (-1) ** h * comb(j - b, h) * simplex(m, l + h) * interval(l + h, b)
        for b in range(j + 1)
        for h in range(j - b + 1)
    ) / (j + 1)


@cache
def centered(m, k, n, e):
    if e == 0:
        return (-1) ** m * simplex(m, k + n) * remote(m, n)
    return (-1) ** (m + (e != 1)) * sum(
        (
            comb(n, j) * F(2, j + 2) * remote(m - 1, n - j) * mean(m, k, n, j, e)
            for j in range(1, n + 1, 2)
        ),
        F(),
    )


def raw(m, k, n, e):
    if e not in (2, 3):
        return centered(m, k, n, e)
    return sum(
        comb(n, j) * (-1 if e == 3 else 1) ** (n - j) * centered(m, k, j, e)
        for j in range(n + 1)
    )


def witness(m, k):
    n = m + k - 1
    return (
        (-1) ** (m + 1)
        * F(2 * f(m), 3 * 6 ** (m - 1))
        * simplex(m, n)
        * F(f(n), f(n + 3))
        * (2 + F(m * (n + 1), 2 * m + n + 2))
    )


def mixed(m, slots):
    coeff = {(0, 0): 1}
    for a, b, sign in slots:
        row = Counter()
        for (k, n), v in coeff.items():
            row[k + 1, n] += a * v
            row[k, n + 1] += b * v
            row[k, n] += sign * b * v
        coeff = dict(row)
    return sum(v * centered(m, k, n, 2) for (k, n), v in coeff.items() if v)


def check(m):
    single = []
    for n in range(m + 10):
        row = [raw(m, 0, n, e) for e in range(5)]
        ref = [diamonds.direct(m, 0, n)] + [
            diamonds.one_edge(m, n, e) for e in range(1, 5)
        ]
        assert row == [F(str(v)) for v in ref]
        single.append(list(map(str, row)))
    signs = [1 if j % 2 == 0 else -1 for j in range(m)]
    req = [(2 * j - 3, (-1) ** j * (j + 1), sg) for j, sg in enumerate(signs)]
    extra = [(0, 1), (3, 2), (-2, -7)]
    records = []
    for k in (0, 1, 2, 5):
        only = [(j + 1, 0, 1) for j in range(k)]
        words = []
        for mask in range(8):
            suffix = [
                (a, b, 1 if mask >> i & 1 else -1) for i, (a, b) in enumerate(extra)
            ]
            words.append(mixed(m, req + only + suffix))
        got = sum(
            (-1) ** (3 - mask.bit_count()) * value for mask, value in enumerate(words)
        )
        expected = (
            8
            * prod(b for a, b in extra)
            * prod(b for a, b, sg in req)
            * f(k)
            * witness(m, k)
        )
        assert got == expected != 0 and abs(expected) <= 8 * max(map(abs, words))
        assert witness(m, k) == centered(m, k, m, 2)
        records.append([k, str(got)])
    # Every singleton has a failing rational list.
    fails = []
    for e in range(5):
        a, b = raw(m, 0, m + 1, e), -raw(m, 1, m, e)
        assert (a or b) and a * raw(m, 1, m, e) + b * raw(m, 0, m + 1, e) == 0
        fails.append([str(a), str(b)])
    return dict(
        blocks=m,
        single_cases=5 * len(single),
        single_digest=sha256(json.dumps(single).encode()).hexdigest(),
        mixed=records,
        failures=fails,
    )


if __name__ == "__main__":
    print(json.dumps([check(m) for m in range(1, 13)], indent=1))
