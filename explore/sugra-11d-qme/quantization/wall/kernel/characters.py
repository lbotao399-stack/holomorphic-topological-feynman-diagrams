"""Character bounds for the first two kernels of skew trace evaluation."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations, product
from math import factorial, prod
from pathlib import Path


def parts(n, lower=1):
    if n == 0:
        yield ()
        return
    for i in range(lower, n + 1):
        for p in parts(n - i, i):
            yield (i,) + p


@cache
def split(p):
    c = Counter(p)
    return [
        (
            tuple(i for i, j in zip(c, v) for _ in range(j)),
            tuple(i for i, j in zip(c, v) for _ in range(c[i] - j)),
        )
        for v in product(*(range(k + 1) for k in c.values()))
    ]


@cache
def mu(n):
    return 1 if n == 1 else -sum(mu(j) for j in range(1, n) if n % j == 0)


@cache
def pbw(p):
    """Power-sum coefficient in all symmetric powers of the free Lie algebra."""
    poly = Counter({0: F(1)})
    for r, k in Counter(p).items():
        g = {r // d: F(mu(d), r) for d in range(1, r + 1) if r % d == 0 and mu(d)}
        for j in range(k):
            g[0] = j
            h = Counter()
            for i, u in poly.items():
                for degree, v in g.items():
                    if v:
                        h[i + degree] += u * v / (j + 1)
            poly = h
    return poly


@cache
def symmetric(a, p):
    if min(a) < 0 or sum(a) > sum(p):
        return F(0)
    if len(a) == 1:
        return pbw(p)[a[0]]
    return sum(pbw(x)[a[0]] * symmetric(a[1:], y) for x, y in split(p) if pbw(x)[a[0]])


@cache
def schur_lie(shape, p):
    if sum(shape) > sum(p):
        return F(0)
    if sum(shape) == sum(p) and len(shape) == 1:
        return pbw(p)[shape[0]]
    return sum(
        parity(s)
        * symmetric(
            tuple(sorted((k + s[i] - i for i, k in enumerate(shape)), reverse=True)), p
        )
        for s in permutations(range(len(shape)))
    )


def parity(p):
    return (-1) ** sum(x > y for i, x in enumerate(p) for y in p[i + 1 :])


@cache
def extra(shape, p):
    if len(shape) == 1:
        return cyclic(shape[0], p)
    return schur_lie(shape, p) - (schur_lie(shape, p[1:]) if p and p[0] == 1 else 0)


@cache
def cyclic(k, p):
    if sum(p) < k:
        return F(0)
    return sum(v for degree, v in pbw(p).items() if degree >= k) - (
        sum(v for degree, v in pbw(p[1:]).items() if degree >= k)
        if p and p[0] == 1
        else 0
    )


@cache
def double(p):
    if sum(p) < 16:
        return F(0)
    return (
        sum(cyclic(8, x) * cyclic(8, y) for x, y in split(p))
        + (cyclic(8, tuple(i // 2 for i in p)) if all(i % 2 == 0 for i in p) else 0)
    ) / 2


@cache
def power(p):
    """Multiply one power sum at a time in the alternating numerator."""
    if not p:
        return {(): 1}
    out = Counter()
    for shape, c in power(p[1:]).items():
        m = p[0]
        n = sum(p)
        b = [(shape[i] if i < len(shape) else 0) - i for i in range(n)]
        for i in range(len(shape) + m):
            a = b[i] + m
            if a in b:
                continue
            j = i
            while j and b[j - 1] < a:
                j -= 1
            z = b[:j] + [a] + b[j:i] + b[i + 1 :]
            out[tuple(v + k for k, v in enumerate(z) if v + k)] += (-1) ** (i - j) * c
    return {k: v for k, v in out.items() if v}


def char(fn, q):
    out = Counter()
    for p in parts(q):
        c = fn(p)
        if c:
            for s, r in power(p).items():
                out[s] += r * c
    assert all(x >= 0 and F(x).denominator == 1 for x in out.values())
    return Counter({s: int(v) for s, v in out.items() if v})


def dimension(s):
    b = [v + len(s) - i - 1 for i, v in enumerate(s)]
    return (
        factorial(sum(s))
        * prod(x - y for i, x in enumerate(b) for y in b[i + 1 :])
        // prod(factorial(x) for x in b)
    )


def size(d):
    return sum(d[s] * dimension(s) for s in d)


@cache
def weight_two(n, counts):
    if n == 0:
        return int(not counts)
    d = 0
    for i, x in enumerate(counts):
        for j in range(i, len(counts)):
            if j == i and x < 2:
                continue
            r = list(counts)
            r[i] -= 1
            r[j] -= 1
            d += weight_two(n - 1, tuple(sorted((z for z in r if z), reverse=True)))
    return d


def lost(n, shape):
    """Jacobi–Trudi at multidegree (2,...,2) on n labels."""
    ans = 0
    for s in permutations(range(len(shape))):
        w = tuple(v + s[i] - i for i, v in enumerate(shape))
        if min(w) >= 0:
            ans += parity(s) * weight_two(
                n, tuple(sorted((x for x in w if x), reverse=True))
            )
    return ans


def descriptor(q):
    return {p[::-1] for p in parts(q) if len(p) == 3 and all(i % 2 for i in p)}


odd = {s for s in descriptor(17) if s[-1] >= 3}
even = {
    p[::-1]
    for p in parts(18)
    if all(j % 2 == 0 for j in p) and (len(p) <= 3 or (len(p) == 4 and p[0] == 2))
}
diag = {(16,), (14, 2), (12, 4), (10, 6), (8, 8)}


def coefficients(p):
    return sum(extra(s, p) for s in diag) - double(p)


def model(p):
    return coefficients(p) + sum(extra(s, p) for s in odd | even)


def label(s):
    return "".join("0123456789abcdefghijklmnop"[t] for t in s)


def check(q, expected):
    e = {label(s): m for s, m in expected.items()}
    f = Path(__file__).with_name(f"bracket{q}.txt")
    for line in f.read_text().splitlines():
        name, m, *columns = line.split()
        assert len(columns) == int(m) == e.pop(name)
    assert not e
    print(q, "brackets", len(expected), sum(expected.values()), size(expected))


def main():
    assert len(odd) == 4 and len(even) == 17 and min(s[0] for s in odd | even) == 6
    x = Counter({s: 1 for s in even})
    print("Cartan", len(even), size(x))
    for q in (17, 18, 19):
        r = char(coefficients, q)
        d = char(model, q)
        print(
            q,
            "Pfaffian",
            len(r),
            sum(r.values()),
            size(r),
            "model",
            len(d),
            sum(d.values()),
            size(d),
        )
        if q == 17:
            assert set(r) == descriptor(q) - odd and set(d) == descriptor(q)
            assert size(d) == lost(17, (17, 17))
        if q == 18:
            assert size(d) == lost(18, (18, 18)) + lost(18, (17, 17, 1, 1))
            assert all(d[s] >= x[s] for s in x)
            check(q, d - x)
        if q == 19:
            check(q, d)


if __name__ == "__main__":
    main()
