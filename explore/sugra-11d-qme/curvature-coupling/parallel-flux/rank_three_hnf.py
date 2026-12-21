"""Recompute all rank-three spectra via images in Hermite normal form.

Use the scaled isometric embedding of the first period lattice into
the second. Reconstruct allowed gluing vectors in the discriminant
group and recover the elementary divisors by integer minors.
"""

import sys
from functools import cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path


def forms(D):
    for b in range(D % 2, isqrt(D // 3) + 1, 2):
        if (b * b + D) % 4:
            continue
        K = (b * b + D) // 4
        for c in range(max(1, b), isqrt(K) + 1):
            if K % c == 0:
                yield K // c, b, c


@cache
def divisors(n):
    return [d for d in range(1, n + 1) if n % d == 0]


def positive(A, d):
    # Columns (x,0), (y,z) of the embedding; w = d det(G_1).
    for x in divisors(A):
        for z in divisors(A):
            m = x * z
            if m > A:
                continue
            for w in divisors(gcd(m, A * A // m)):
                E = A * A * d // (m * w)
                for a, b, c in forms(E):
                    if a * x * x % A:
                        continue
                    for y in range(x):
                        if (
                            A * y % m
                            or x * (2 * a * y + b * z) % A
                            or (a * y * y + b * y * z + c * z * z) % A
                        ):
                            continue
                        Q = (
                            a * x * x // A,
                            x * (2 * a * y + b * z) // A,
                            (a * y * y + b * y * z + c * z * z) // A,
                        )
                        N = (2 * c * z + y * b, -b * z - 2 * a * y, -x * b, 2 * a * x)
                        if any(t * w % A for t in N):
                            continue
                        W = tuple(t * w // A for t in N)
                        if gcd(d, *W) != 1:
                            continue
                        assert 4 * Q[0] * Q[2] - Q[1] ** 2 == d * m // w
                        yield Q, (a, b, c), W


@cache
def discr(Q):
    # Generate the full dual modulo the lattice using both adjugate columns.
    a, b, c = Q
    D = 4 * a * c - b * b
    seen = {(0, 0)}
    work = [(0, 0)]
    while work:
        u, v = work.pop()
        for x, y in [(2 * c, -b), (-b, 2 * a)]:
            z = ((u + x) % D, (v + y) % D)
            if z not in seen:
                seen.add(z)
                work.append(z)
    assert len(seen) == D
    out = []
    for u, v in sorted(seen):
        h = gcd(u, v, D)
        x, y, g = u // h, v // h, D // h
        out.append((g, x, y, 2 * (a * x * x + b * x * y + c * y * y) % (2 * g * g)))
    return out


@cache
def glue(Q, s, d):
    return [(g, x, y) for g, x, y, v in discr(Q) if g % d == 0 and s % (2 * g * g) == v]


def reduce_binary(Q):
    a, b, c = Q
    while True:
        if a < c:
            a, c = c, a
        if abs(b) <= c:
            return a, abs(b), c
        r = (b + c) // (2 * c)
        a, b = a - r * b + r * r * c, b - 2 * r * c


def smith(N):
    u, v, w, x, y, z, r, s, t = N
    det = abs(u * (y * t - z * s) - v * (x * t - z * r) + w * (x * s - y * r))
    minor = gcd(
        *(
            N[i + 3 * k] * N[j + 3 * l] - N[i + 3 * l] * N[j + 3 * k]
            for i, j, k, l in product(range(3), repeat=4)
        )
    )
    content = gcd(*N)
    return content, minor // content, det // minor


def alternate(q):
    out = set()
    for A in range(1, q):
        B = 2 * (q - A)
        if A == B:
            continue
        for d in divisors(abs(B - A)):
            for Q, R, W in positive(A, d):
                pair = tuple(sorted((reduce_binary(Q), R)))
                for k in divisors(B):
                    s = d * k
                    if s < 4 or s % 2:
                        continue
                    for l in divisors(B // k):
                        h = d * l
                        t = isqrt(B // (k * l))
                        if h < 4 or h % 2 or t * t * k * l != B or gcd(t, d) != 1:
                            continue
                        for g, x, y in glue(Q, s, d):
                            for j, m, n in glue(R, h, d):
                                N = (
                                    W[0] + t * x * m,
                                    W[1] + t * x * n,
                                    -t * x * j,
                                    W[2] + t * y * m,
                                    W[3] + t * y * n,
                                    -t * y * j,
                                    -t * g * m,
                                    -t * g * n,
                                    t * g * j,
                                )
                                if any(u % d for u in N):
                                    continue
                                assert (A - B) % g == (A - B) % j == 0
                                ds = smith(tuple(u // d for u in N))
                                out.add((A, B, ds, d, pair))
    return out


if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from rank_three import census

    count = 0
    for q in range(1, 25):
        out = alternate(q)
        orig = set(census(q))
        if orig != out:
            print(
                q,
                len(orig),
                len(out),
                "missing",
                list(orig - out)[:1],
                "extra",
                list(out - orig)[:1],
            )
        assert orig == out
        count += len(out)
    print("HNF comparisons", count)
