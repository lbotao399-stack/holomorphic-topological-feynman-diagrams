"""Weyl multiplicities and symplectic highest polynomials for the open set."""

import subprocess
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path


@lru_cache(None)
# Multiply by exterior characters, reflecting shifted weights.
def shapes(m, r, u):
    W = Counter({(m, 0): 1})
    e = ((1, 0), (-1, 0), (0, 1), (0, -1))
    for k in (r, 1 - u):
        up = Counter()
        for (a, b), v in W.items():
            for t in combinations(e, k):
                i = 2 + a + sum(z[0] for z in t)
                j = 1 + b + sum(z[1] for z in t)
                if not i or not j or abs(i) == abs(j):
                    continue
                s = (-1 if abs(i) < abs(j) else 1) * (-1 if i * j < 0 else 1)
                i, j = sorted((abs(i), abs(j)), reverse=True)
                up[i - 2, j - 1] += s * v
        W = +up
    return set(W)


@lru_cache(None)
# First coordinates, leading minors and symplectic pairings.
def columns(n, h, s, a, b):
    if a + b > s or min(a, b) < 0 or (s - a - b) % 2 or (n < 2 and (b > 0 or a < s)):
        return []
    pairs = list(combinations(range(n), 2))

    def multi(n, d):
        if d == 0:
            yield (0,) * n
        elif n == 0:
            return
        elif n == 1:
            yield (d,)
        else:
            for j in range(d + 1):
                for z in multi(n - 1, d - j):
                    yield (j, *z)

    out = []
    for A, B, C in product(
        multi(n, a - b), multi(len(pairs), b), multi(len(pairs), (s - a - b) // 2)
    ):
        if n == 3 and B[0] and A[2]:
            continue
        p = list(A)
        for (i, j), z, w in zip(pairs, B, C):
            p[i] += z + w
            p[j] += z + w
        if any(p[i] < (3 if i < h else 1) for i in range(n)):
            continue
        out.append((A, B, C))
    return out


@lru_cache(None)
def base(start, n):
    return {
        (s * n, i * n, j * n): (s - abs(i) - abs(j)) // 2 + 1
        for s in range(start, 30 // n + 1)
        for i in range(-s, s + 1)
        for j in range(-s + abs(i), s - abs(i) + 1, 2)
    }


@lru_cache(None)
# Newton identities in the horizontal and vertical exterior powers.
def product_power(h, v):
    if h + v == 0:
        return {(0, 0, 0): 1}
    i = h if h else v
    w = defaultdict(int)
    for n in range(1, i + 1):
        a = base(3 if h else 1, n)
        b = product_power(h - n if h else h, v if h else v - n)
        for (s, x, y), z in a.items():
            for (t, l, r), u in b.items():
                if s + t < 30:
                    w[s + t, x + l, y + r] += u * z * (1 if n % 2 else -1)
    assert all(z % i == 0 for z in w.values())
    return {k: z // i for k, z in w.items() if z}


# Weyl denominator with rho=(2,1).
def dimension(h, v, s, a, b):
    t = product_power(h, v)
    return sum(
        m * t.get((s, a + 2 - i, b + 1 - j), 0)
        for m, i, j in [
            (1, 2, 1),
            (-1, 1, 2),
            (-1, -2, 1),
            (1, -1, 2),
            (-1, 2, -1),
            (1, 1, -2),
            (1, -2, -1),
            (-1, -1, -2),
        ]
    )


def picks(h, v, s, a, b):
    if h < 0:
        return []
    n = h + v
    pairs = list(combinations(range(n), 2))
    cols = []
    for A, B, C in columns(n, h, s, a, b):
        o = list(A)
        for (i, j), u, w in zip(pairs, B, C):
            o[i] += u + w
            o[j] += u + w
        if any(o[i] > o[i + 1] for i in range(n - 1) if i != h - 1):
            continue
        ids = [i for i, z in enumerate((*A, *B, *C)) for _ in range(z)]
        cols.append(" ".join(map(str, [*o, len(ids), *ids])))
    return cols


def run(n, fd):
    cases = []
    for v in range(n + 1):
        h = n - v
        arr = set()
        for u in (0, 1):
            for r in range(4):
                for m in range(30):
                    s = 23 + 2 * h - r - u - m
                    if s < 3 * h + v:
                        continue
                    for a, b in shapes(m, r, u):
                        arr.add((h, v, s, a, b))
        for t in sorted(arr):
            h, v, s, a, b = t
            d = dimension(*t)
            if d == 0:
                continue
            a0 = picks(h - 1, v, s - 2, a, b)
            b0 = picks(h, v, s, a, b)
            assert len(b0) >= d
            print(h, v, s, a, b, d, len(a0), len(b0), file=fd)
            for c in a0 + b0:
                print(c, file=fd)
            cases.append((h, v, s, a, b, d))
    return cases


def main():
    here = Path(__file__).resolve().parent
    assert __debug__
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        cases = []
        with (tmp / "data").open("w") as fd:
            for n in (1, 2, 3):
                cases.extend(run(n, fd))
        assert len(cases) == 727
        for prime in (1009, 1013):
            subprocess.run(
                [
                    "c++",
                    "-O3",
                    "-std=c++17",
                    f"-DPRIME={prime}",
                    str(here / "open.cpp"),
                    "-o",
                    str(tmp / "test"),
                ],
                check=True,
            )
            with (tmp / "data").open() as fd:
                out = subprocess.check_output(
                    [str(tmp / "test")], stdin=fd, text=True
                ).splitlines()
            assert len(out) == len(cases)
            print("prime", prime)
            print("h v degree a b dim incoming outgoing")
            sums = defaultdict(Counter)
            for check, line in zip(cases, out):
                *label, incoming, outgoing, left = map(int, line.split())
                assert (
                    tuple(label) == check
                    and left == 0
                    and incoming + outgoing == check[-1]
                )
                print(*label, incoming, outgoing)
                n = check[0] + check[1]
                sums[n].update(
                    {
                        "sectors": 1,
                        "dim": check[-1],
                        "incoming": incoming,
                        "outgoing": outgoing,
                    }
                )
            for n in sorted(sums):
                print("degree", n, dict(sums[n]))


if __name__ == "__main__":
    main()
