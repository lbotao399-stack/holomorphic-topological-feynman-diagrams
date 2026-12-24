"""Exact tests on strict three-variable vector fields and ordered coefficients."""

import io
import subprocess
import tempfile
from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache, lru_cache
from itertools import combinations, pairwise, product
from math import factorial
from pathlib import Path

assert __debug__


@cache
def partitions(n, bound=None):
    if n == 0:
        return ((),)
    if bound is None:
        bound = n
    return tuple(
        (i,) + x for i in range(min(n, bound), 0, -1) for x in partitions(n - i, i)
    )


def centralizer(cycles):
    c = 1
    for j, r in Counter(cycles).items():
        c *= j**r * factorial(r)
    return c


@cache
def prodL(v, m):
    def add(i):
        return tuple(x - int(k == i) for k, x in enumerate(v))

    def hp(v, m):
        for b, c in product(*(range(min(m, x - y) + 1) for x, y in pairwise(v))):
            if b + c <= m:
                yield v[0] + m - b - c, v[1] + b, v[2] + c

    out = Counter(
        x for i in range(3) if i == 2 or v[i] > v[i + 1] for x in hp(add(i), m)
    )
    out.subtract(hp(v, m - 1))
    assert not -out
    return +out


@cache
def wedy(m, h):
    A = Counter()
    for cyc in partitions(h):
        r = Counter(
            {(2, 1, 0): (-1) ** (h - len(cyc)) * factorial(h) // centralizer(cyc)}
        )
        for d in cyc:
            s = Counter()
            M = Counter()
            for i in range(m + 1):
                for j in range(m - i + 1):
                    for k in range(3):
                        w = tuple(
                            d * (u - (label == k))
                            for label, u in enumerate((i, j, m - i - j))
                        )
                        M[w] += 1
            for i in range(m):
                for j in range(m - i):
                    M[(d * i, d * j, d * (m - 1 - i - j))] -= 1
            for a, v in r.items():
                if v:
                    for w, c in M.items():
                        y = tuple(i + j for i, j in zip(a, w))
                        if len(set(y)) < 3:
                            continue
                        sign = (-1) ** sum(
                            y[i] < y[j] for i, j in combinations(range(3), 2)
                        )
                        s[tuple(sorted(y, reverse=True))] += sign * v * c
            r = s
        A.update({(a - 2, b - 1, c): x for (a, b, c), x in r.items()})
    assert all(v % factorial(h) == 0 for v in A.values())
    return {a: v // factorial(h) for a, v in A.items() if v}


@cache
def coeff(ms):
    if not ms:
        return Counter({(0, 0, 0): 1})
    if len(set(ms)) == 1:
        return Counter(wedy(ms[0], len(ms)))
    if ms.count(ms[-1]) == 1:
        return sum(
            (
                Counter({b: t * n for b, t in prodL(a, ms[-1]).items()})
                for a, n in coeff(ms[:-1]).items()
            ),
            Counter(),
        )
    if ms.count(ms[0]) == 1:
        return sum(
            (
                Counter({b: t * n for b, t in prodL(a, ms[0]).items()})
                for a, n in coeff(ms[1:]).items()
            ),
            Counter(),
        )
    raise ValueError(ms)


@lru_cache(24)
def tableaux(shape, n, largest=False):
    a = []

    def rec(j, prev):
        if j == max(shape, default=0):
            yield tuple(a)
            return
        label = sum(x > j for x in shape)
        for mask in combinations(range(n), label):
            if any(x > y for x, y in zip(prev, mask)):
                continue
            if largest and any(k in mask for k in set().union(*a)):
                continue
            a.append(mask)
            yield from rec(j + 1, mask)
            a.pop()

    return list(rec(0, ()))


def cols(a, orders):
    n = len(orders)
    pos = tuple(x for x in a if x > 0)
    neg = tuple(-x for x in reversed(a) if x < 0)
    polarizations = defaultdict(list)
    # degree sorted tableau on n labels with negative trailing columns.
    for y in tableaux(neg, n, True):
        free = set().union(*y)
        for f in product(
            *[
                ([None] if i in free else [j for j in range(n) if j != i])
                for i in range(n)
            ]
        ):
            sizes = tuple(orders[i] - f.count(i) for i in range(n))
            if min(sizes) < 0:
                continue
            codes = [16 + sum(1 << i for i in c) for c in y]
            codes.extend(32 + 4 * i + j for i, j in enumerate(f) if j is not None)
            polarizations[sizes].append(codes)
    out = []
    for z in tableaux(pos, n):
        sizes = tuple(sum(i in c for c in z) for i in range(n))
        if sizes not in polarizations:
            continue
        head = [sum(1 << i for i in c) for c in z]
        out.extend(
            " ".join(map(str, [len(q) + len(head), *head, *q]))
            for q in polarizations[sizes]
        )
    return out


@cache
def weak(n, d):
    return (
        [z for z in product(range(d + 1), repeat=n) if sum(z) == d]
        if n
        else ([()] if d == 0 else [])
    )


def Mprofiles(a, h, r, S, cut):
    e = sum(a)
    for s in range(h + 1 - r, min(S + 1, e + 2 - cut)):
        for j in range(h, s + r):
            for p in partitions(j):
                if len(p) != h:
                    continue
                for w in weak(r - 1, s + r - 1 - j):
                    yield tuple(i + 1 for i in p[::-1]) + w + (e + 1 - s,)


@cache
def mprod(m, h):
    out = coeff(m[:h])
    for j in m[h:]:
        z = Counter()
        for k, v in out.items():
            z.update({a: v * c for a, c in prodL(k, j).items()})
        out = z
    return out


def msize(a, m, h):
    return sum(v * prodL(k, m[-1]).get(a, 0) for k, v in mprod(m[:-1], h).items())


def mdata(a, h, r, S, cut):
    A = {m: d for m in Mprofiles(a, h, r, S, cut) if (d := msize(a, m, h))}
    B = list(Mprofiles(a, h + 1, r, S, cut))
    n = sum(A.values())
    z = io.StringIO()
    print(h + r, h, len(A), len(B), n, file=z)
    for m, d in A.items():
        c = cols(a, m)
        if len(c) < d:
            raise AssertionError(a, m, d, len(c))
        print(*m, d, len(c), file=z)
        print(*c, sep="\n", file=z)
    for m in B:
        print(*m, n + 8, file=z)
    return z.getvalue(), n


def rank(program, a, h, r, S, cut):
    if h < 0:
        return 0, 0
    text, n = mdata(a, h, r, S, cut)
    if not n:
        return 0, 0
    program.stdin.write(text)
    program.stdin.flush()
    i, d, k = map(int, program.stdout.readline().split())
    assert i == h + r and d == n
    return d, k


def test(program, base, h, r, S, low, high, cut):
    # Filter by total weight on all but the last coefficient. Only types
    # passed by the preceding test can have a class in the middle degree.
    assert max(sum(k) for k in base) <= S
    cases = sorted(
        {
            a
            for k in base
            for t in range(cut, high + 2 - k[2])
            for a in prodL(k, t)
            if low <= a[0] <= high
        }
    )
    total = Counter()
    rem = []
    for a in cases:
        d, y = rank(program, a, h, r, S, cut)
        _, x = rank(program, a, h - 1, r, S, cut)
        assert x + y <= d
        total.update({"d": d, "x": x, "y": y})
        if x + y < d:
            rem.append(a)
    print(
        "h r cut S first-row cases dimension ranks remainder",
        h,
        r,
        cut,
        S,
        low,
        high,
        len(cases),
        total["d"],
        total["x"],
        total["y"],
        total["d"] - total["x"] - total["y"],
    )
    if rem:
        print("remaining types", *rem)
    return rem


def strict(program):
    H0 = [(0, 0, 0)]
    H1 = [(2, 0, -1)]
    # Mark one strict input using the Euler derivation. The last field
    # has Taylor order at least two.
    H2 = test(program, H1, 1, 1, 2, -3, 16, 2)
    H3 = test(program, H2, 2, 1, 4, -3, 15, 2)
    assert not test(program, H3, 3, 1, 6, 11, 14, 2)
    # Additional coefficient arguments now have all Taylor orders.
    for j, start in enumerate([H0, H1, H2, H3]):
        current = start
        for r in range(1, min(5 - j, 4)):
            last = r == min(4 - j, 3)
            top = 14 + min(4 - j, 3) - r
            current = test(
                program,
                current,
                j,
                r,
                [1, 2, 5, 6][j] if r == 1 else [0, 1, 4][j],
                11 if last else -5,
                top,
                0,
            )
            assert all(a[0] < 11 for a in current)


def width():
    bounds = defaultdict(set)

    def point(h, r, d):
        if h < 0:
            return
        if r < 0:
            raise ValueError(h, r, d)
        a = max(0, r - 2)
        for k in range(d, d + min(r, 2) + 2):
            bounds[h, a].add(k)
            if h >= 3:
                bounds[h - 3, a].add(k)

    def test(h, r, d):
        if h < 0:
            return
        if r <= 0:
            assert h <= 1
            return
        point(h, r - 1, d)
        point(h - 1, r - 1, d)
        test(h - 2, r - 1, d + 1)

    for z, e, k, g, j in product(range(3), range(2), range(4), range(2), range(5)):
        if z and e or g > e:
            continue
        # z=0 main, 1 kappa, 2 sigma
        r = [2, 1, 3][z]
        n = 7 - int(bool(z)) - e - k
        if k > 2:
            continue
        D = 33 + j + (z == 1) - g
        if D % 3:
            continue
        for t in range(min(n - r - j, 4 + 2 * k + g - j) + 1):
            if j == 0 and r - 1 + t + k < 2:
                continue
            h = n - r - j - t
            test(h, r + t, D // 3)
    for (h, a), w in sorted(bounds.items()):
        assert 0 <= h <= 4 and 0 <= a <= 4 - h and min(w) >= 11
        assert max(w) <= 14 + (h + a <= 1)
        print("point degree, active coefficients, first row", h, a, min(w), max(w))


def main():
    parser = ArgumentParser()
    parser.add_argument("--prime", type=int, choices=(1009, 1013), default=1009)
    args = parser.parse_args()
    width()
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "normal"
        subprocess.run(
            [
                "c++",
                "-std=c++20",
                "-O3",
                "-DPRIME=" + str(args.prime),
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with subprocess.Popen(
            [str(exe)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True
        ) as program:
            strict(program)
            program.stdin.close()
            assert program.wait() == 0


if __name__ == "__main__":
    main()
