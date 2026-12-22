"""High vertical charges in the four-quadratic restriction."""

from math import comb
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pure-nine"))
from relations import QB, br, relation, kernel


def ch(i):
    a, b, c = QB[i]
    return (b >= 3) + (c >= 3) - (a >= 3)


Y, R, Z = ([i for i in range(70) if ch(i) == v] for v in [2, 1, 0])


def inputs(r, k):
    if k == 1:
        for t in combinations(Y, r - 1):
            for x in R:
                yield tuple(sorted(t + (x,)))
    else:
        for t in combinations(Y, r - 2):
            for u in combinations(R, 2):
                yield tuple(sorted(t + u))
        for t in combinations(Y, r - 1):
            for x in Z:
                yield tuple(sorted(t + (x,)))


def ker(k):
    blocks = defaultdict(list)
    for t in inputs(5, k):
        w = [0] * 5
        for x in t:
            i, j, g = QB[x]
            w[i] -= 1
            w[j] += 1
            w[g] += 1
        num = sum(len(br(i, j)) for i, j in combinations(t, 2))
        blocks[tuple(w)].append((num, t))
    for g in blocks.values():
        for r in kernel([t for n, t in sorted(g)], cap=800):
            a = Counter()
            for t, z in r:
                for u, f in relation(t).items():
                    a[u] += z * f
            assert not any(a.values())
            yield r


def rank(rows, p):
    pvt = {}
    n = 0
    for row in rows:
        n += 1
        r = {j: z % p for j, z in row.items() if z % p}
        while r:
            j = min(r)
            z = r[j]
            if j not in pvt:
                inv = pow(z, -1, p)
                pvt[j] = {i: w * inv % p for i, w in r.items()}
                break
            for i, w in pvt[j].items():
                f = (r.get(i, 0) - z * w) % p
                if f:
                    r[i] = f
                else:
                    r.pop(i, None)
    print("count", n, "rank", len(pvt))
    return len(pvt)


def rows(k, e):
    nr = 0
    for H in ker(k):
        nr += 1
        A = defaultdict(Counter)
        for t, z in H:
            for i, x in enumerate(t):
                if ch(x) != 2:
                    continue
                u = t[:i] + t[i + 1 :]
                a, b, c = QB[x]
                o = (2 * a + b - 3, 2 * a + c - 3)
                for l in range(6 if e else 1):
                    mon = tuple(sorted(o + (l,))) if e else o
                    A[mon][u, l] += z * (-1) ** i
        yield from A.values()
    print("relations", nr)


def check(prime):
    for k in [1, 2]:
        print("charge", 8 - k, "prime", prime)
        a = rank((relation(t) for t in inputs(4, k)), prime)
        for e in range(3 - k):
            n = 6 if e else 1
            b = rank(rows(k, e), prime)
            dim = n * len(list(inputs(4, k)))
            print("principal degree", e, "image", a * n, "tests", b, "dimension", dim)
            assert a * n + b == dim


def principal(extra, vertical):
    # The exceptional first relation is in the Cartan product.
    # Retain just the fully symmetric horizontal and vertical projections
    # before tensoring the remaining horizontal coefficients.
    for marked in combinations(range(9), 5):
        for i in range(3):
            for j in range(3) if extra else [None]:
                for weight in range(3 + extra + vertical):
                    panel = []
                    for b in range(3 + extra if j == i else 3):
                        for c in range(1 + extra if j != i else 1):
                            last = weight - b - c
                            if not 0 <= last <= vertical:
                                continue
                            f = comb(2 + (j == i), b) * comb(vertical, last)
                            row = Counter()
                            for pos, field in enumerate(marked):
                                if field // 3 != i:
                                    continue
                                value = field % 3
                                if j == i:
                                    if not 0 <= b - value <= 1:
                                        continue
                                    h = 2 * j + (b - value)
                                else:
                                    if value != b:
                                        continue
                                    h = 2 * j + c if extra else 0
                                u = marked[:pos] + marked[pos + 1 :]
                                row[u, h, last] += (-1) ** pos
                            panel.append((f, row))
                    if not panel:
                        continue
                    f0, first = panel[0]
                    for f, r in panel[1:]:
                        eq = Counter()
                        for a, z in first.items():
                            eq[a] += z * f
                        for a, z in r.items():
                            eq[a] -= z * f0
                        yield eq


def thin(prime):
    for e, t in [(0, 2), (1, 1), (1, 2), (1, 3)]:
        dim = 126 * (t + 1) * (6 if e else 1)
        print("first relation", e + 2, "vertical", t, "prime", prime)
        assert rank(principal(e, t), prime) == dim


if __name__ == "__main__":
    assert __debug__
    for prime in (1009, 1013):
        check(prime)
        thin(prime)
