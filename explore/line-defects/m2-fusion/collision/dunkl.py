"""Check signed polynomial Dunkl actions against the gauged meromorphic coproduct."""

import sys
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod
from pathlib import Path

# Load only the adjacent-swap orbit and restriction routines.
sys.path.insert(0, str(Path(__file__).parent))
from spin import basis, restrict, sw, trim


def y(p, i, j, sigma):
    out = Counter()
    for (e, w), v in p.items():
        if e[i]:
            ee = list(e)
            ee[i] -= 1
            out[tuple(ee), w] += v * sigma * j * e[i]
        for k in range(len(e)):
            if i == k:
                continue
            a, b = e[i], e[k]
            for t in range(min(a, b), max(a, b)):
                ee = list(e)
                ee[i] = t
                ee[k] = a + b - 1 - t
                out[tuple(ee), w] -= sigma * v * (1 if a > b else -1)
    return trim(out)


def add(r, p, c):
    for key, v in p.items():
        r[key] += c * v


def xis(p, i):
    # E^1_2 in one-based indexing.
    return {(e, (*w[:i], 0, *w[i + 1 :])): v for (e, w), v in p.items() if w[i] == 1}


def actual(p, N, j, s):
    t20, T10 = Counter(), Counter()
    for i in range(N):
        u = y(p, i, j, s)
        add(t20, y(u, i, j, s), Q(s, j))
        add(T10, xis(u, i), 1)
    return trim(t20), trim(T10)


def omega(f, A, B):
    r = Counter()
    for (e, w), v in f.items():
        for i in A:
            for l in B:
                r[e, sw(w, i, l)] += v
    return trim(r)


def colour(f, A):
    out = Counter()
    for i in A:
        add(out, xis(f, i), 1)
    return trim(out)


def value(f, q):
    r = Counter()
    for (e, w), v in f.items():
        r[((), w)] += v * prod(x**d for x, d in zip(q, e))
    return trim(r)


def reduced(f, q, sizes, j, s):
    # Evaluate phi Delta(.) phi^{-1} on the polynomial spin section.
    eps = s * j
    blocks = [range(sum(sizes[:i]), sum(sizes[: i + 1])) for i in range(len(sizes))]
    t20, T10 = Counter(), Counter()
    g = value(f, q)
    for a, A in enumerate(blocks):
        n = len(A)
        dlog = sum(
            Q(n * len(B), j * (q[a] - q[b])) for b, B in enumerate(blocks) if a != b
        )
        d2log = -sum(
            Q(n * len(B), j * (q[a] - q[b]) ** 2)
            for b, B in enumerate(blocks)
            if a != b
        )
        D, D2 = Counter(), Counter()
        for (e, w), v in f.items():
            v *= prod(x**d for x, d in zip(q, e))
            d = Q(e[a], q[a])
            D[(), w] += v * (d - dlog)
            D2[(), w] += v * (
                d * Q(e[a] - 1, q[a]) - 2 * d * dlog + dlog * dlog - d2log
            )
        add(t20, D2, Q(eps, n))
        add(T10, colour(D, A), Q(eps, n))
    for a, b in combinations(range(len(sizes)), 2):
        d = q[a] - q[b]
        A, B = blocks[a], blocks[b]
        h = omega(g, A, B)
        add(t20, h, Q(-2, d * d))
        add(t20, g, Q(-2 * len(A) * len(B), eps * d * d))
        add(T10, colour(h, A), Q(1, d))
        add(T10, omega(colour(g, A), A, B), Q(-1, d))
    return trim(t20), trim(T10)


def test(j, m, n, s, counts):
    N = m * j + n
    sizes = [j] * m + [1] * n
    assert sum(counts) == N
    words = sorted(
        set(permutations(tuple(i for i, v in enumerate(counts) for _ in range(v))))
    )
    tests = 0
    hits = [0, 0]
    for degree in range(2, 5):
        for p in basis(j, 0, N, s, words, degree):
            obs = actual(p, N, j, s)
            for q in [(-2, 3, 7, 11)[: m + n], (5, 1, -1, -3)[: m + n]]:
                want = reduced(restrict(p, j, m), q, sizes, j, s)
                got = tuple(value(restrict(v, j, m), q) for v in obs)
                assert got == want, (p, got, want, sizes, q)
                tests += 1
                for i in range(2):
                    hits[i] += bool(got[i])
    print(f"{sizes} {s:+} cases={tests}, nonzero t20,T10={hits}")


if __name__ == "__main__":
    for sign in (1, -1):
        test(2, 1, 0, sign, (1, 1))
        test(2, 1, 2, sign, (2, 1, 1))
        test(2, 2, 1, sign, (2, 2, 1))
        test(3, 1, 1, sign, (2, 1, 1))
        test(3, 1, 1, sign, (1, 1, 1, 1))
        test(3, 2, 0, sign, (2, 2, 1, 1))
