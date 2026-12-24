"""Test the seven toric residues directly on the supported vertical complex."""

from array import array
from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from io import StringIO
from math import comb, isqrt, lcm, prod
from subprocess import check_output
from sys import argv

a = (0, 0)


def words():
    # Two exterior slots, signed even count three, R=4.
    modes = [(i, j) for i in range(10) for j in range(5)]

    def seq(t, y, d, start=0):
        if not d and not t and not y:
            yield ()
            return
        for k in range(start, len(modes)):
            i, j = modes[k]
            if i > t:
                break
            if j > y or not d and not i + j:
                continue
            next_key = k + 1 if d > 1 else (0 if d else k)
            for rest in seq(t - i, y - j, max(0, d - 1), next_key):
                yield (modes[k],) + rest

    for w in seq(9, 4, 2):
        X, Y = w[:2], w[2:]
        q = len(Y) - 3
        if q > 0:
            yield X, Y, q


@cache
def split(target):
    i, j = target
    out = []
    for p in range(i + 2):
        for r in range(j + 1):
            k, l = i + 1 - p, j - r
            b = (r + 1) * k - (l + 1) * p
            if b:
                out.append(((p, r), (k, l), b))
    return out


def column(X, Y, q):
    # Both parts use the negative of the cochain differential.
    v = Counter()

    def term(U, Z, p, c):
        if len(set(U)) != len(U):
            return
        neg = sum(x > y for i, y in enumerate(U) for x in U[:i])
        v[(tuple(sorted(U)), tuple(sorted(Z)), p)] += c * (-1) ** neg

    for i, x in enumerate(X):
        for V, W, b in split(x):
            if V < W:
                term((V, W) + X[:i] + X[i + 1 :], Y, q, b * (-1) ** i)
    for t, power in list(Counter(Y).items()) + [(a, -q)]:
        z = list(Y)
        if t != a:
            z.remove(t)
        for V, W, b in split(t):
            pole = q + int(t == a) - int(W == a)
            if pole:
                term((V,) + X, z + ([] if W == a else [W]), pole, power * b)
    return {k: c for k, c in v.items() if c}


def residue(X, Y, q):
    if X[0] != a or not X[1][1]:
        return None
    factors = X[1:] + Y
    multiplier = prod(comb(j + 1, i) for i, j in factors)
    if not multiplier:
        return None
    assert sum(j + 1 - i for i, j in factors) - q == -1
    profile = (X[1][1], tuple(sorted(j for i, j in Y if j)))
    assert sum(j == 0 for i, j in Y) - q == 3 - len(profile[1])
    return profile, multiplier


def reconstruct(u, M):
    if not u:
        return Fraction(0)
    b = isqrt(M // 2)
    a0, a1 = M, u
    v0, v1 = 0, 1
    while a1 > b:
        q = a0 // a1
        a0, a1 = a1, a0 - q * a1
        v0, v1 = v1, v0 - q * v1
    assert v1 and abs(v1) <= b and a1
    return Fraction(a1, v1)


def main(solver):
    rows = defaultdict(dict)
    tests = defaultdict(dict)
    n = 0
    for i, w in enumerate(words()):
        n += 1
        for j, v in column(*w).items():
            rows[j][i] = v
        e = residue(*w)
        if e is not None:
            tests[e[0]][i] = e[1]
    rows = list(rows.values())
    profiles = sorted(tests)
    m, h = len(rows), len(profiles)
    assert (n, m, h) == (7416, 10578, 7)
    stream = StringIO()
    print(n, m, h, file=stream)
    for row in rows + [tests[k] for k in profiles]:
        print(len(row), *(y for pair in row.items() for y in pair), file=stream)
    digits = array("i", check_output([solver], input=stream.getvalue().encode("ascii")))
    assert len(digits) == 24 * h * m and all(0 <= d < 251 for d in digits)
    print("Supported vertical rows columns projections", m, n, h)
    print("Odd even denominator nonzero rows verified columns")
    for i, profile in enumerate(profiles):
        y = [0] * m
        for step in reversed(range(24)):
            k = (step * h + i) * m
            y = [251 * u + v for u, v in zip(y, digits[k : k + m], strict=True)]
        values = [reconstruct(u, 251**24) for u in y]
        den = lcm(*(v.denominator for v in values))
        check = [0] * n
        for row, value in zip(rows, values, strict=True):
            if value:
                z = value.numerator * (den // value.denominator)
                for j, v in row.items():
                    check[j] += z * v
        for j, v in tests[profile].items():
            check[j] -= den * v
        assert not any(check)
        print(*profile, den, sum(bool(v) for v in values), n)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main(argv[1])
