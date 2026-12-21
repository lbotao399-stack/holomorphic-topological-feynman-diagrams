"""Smooth rank-three integral K3 flux, unequal positive and negative masses.

Enumerate reduced period lattices and the cyclic glue along the negative
line. Entries of N are always in bases of the saturated rank-three images.
"""

import sys
from collections import defaultdict
from functools import cache
from itertools import product
from math import gcd, isqrt
from pathlib import Path

from flint import fmpz_mat

sys.path.insert(0, str(Path(__file__).resolve().parent))
from k3_levels import H


@cache
def divisors(n):
    return tuple(d for d in range(1, n + 1) if n % d == 0)


@cache
def reduced(D):
    return tuple(
        ((D + b * b) // (4 * c), b, c)
        for c in range(1, isqrt(D // 3) + 1)
        for b in range(c + 1)
        if (D + b * b) % (4 * c) == 0 and D + b * b >= 4 * c * c
    )


def disc(Q):
    a, b, c = Q
    return 4 * a * c - b * b


@cache
def choices(D, s, d, h):
    """Glue (w+r)/g to a binary lattice of determinant D, r squared = -s."""
    a0 = gcd(D, s, h)
    out = []
    for g in divisors(a0):
        if g % d or (D * s) % (2 * g * g):
            continue
        for Q in reduced(D):
            a, b, c = Q
            for x, y in product(range(g), repeat=2):
                if gcd(g, x, y) != 1:
                    continue
                if (2 * a * x + b * y) % g or (b * x + 2 * c * y) % g:
                    continue
                if (2 * (a * x * x + b * x * y + c * y * y) - s) % (2 * g * g):
                    continue
                out.append((Q, s, g, x, y))
    return tuple(out)


@cache
def matrices(A, d, Q, R):
    """First row length, mutual pairing and both signs of the determinant."""
    a, b, c = Q
    f, e, h = R
    D = disc(Q)
    E = disc(R)
    V = A * d * d
    if V * b % D or 2 * c * V % D or 2 * a * V % D:
        return ()
    norm = 2 * c * V // D
    cross = -b * V // D
    det = V // isqrt(D * E)
    out = []
    for x in range(isqrt(2 * h * norm // E) + 1):
        n = 2 * h * norm - E * x * x
        if n < 0 or isqrt(n) ** 2 != n:
            continue
        z = isqrt(n)
        for u in sorted({z, -z}):
            if (u - e * x) % (2 * h):
                continue
            y = (u - e * x) // (2 * h)
            if x == 0 and y <= 0:
                continue
            for k in (det, -det):
                w = cross * x - k * (e * x + 2 * h * y)
                v = cross * y + k * (2 * f * x + e * y)
                if w % norm or v % norm:
                    continue
                w //= norm
                v //= norm
                assert (
                    x * v - w * y == k
                    and (2 * f * w * w + 2 * e * w * v + 2 * h * v * v) * D == 2 * a * V
                )
                if gcd(x, y, w, v, d) != 1:
                    continue
                out.append((x, y, w, v))
    return tuple(out)


def flux(T, U, W, t, d):
    """Expand W/d + (t/d) r_1 tensor r_2 in the two glued bases."""
    _Q, _s, g, x, y = T
    _R, _r, j, m, n = U
    a, b, c, e = W
    N = [
        a + t * x * m,
        b + t * x * n,
        -t * j * x,
        c + t * y * m,
        e + t * y * n,
        -t * j * y,
        -t * g * m,
        -t * g * n,
        t * g * j,
    ]
    if any(z % d for z in N):
        return None
    return tuple(z // d for z in N)


def glued(T):
    (a, b, c), s, g, x, y = T
    p = (2 * a * x + b * y) // g
    v = (b * x + 2 * c * y) // g
    return fmpz_mat(
        [[2 * a, b, p], [b, 2 * c, v], [p, v, (p * x + v * y - s // g) // g]]
    )


@cache
def discriminants(A, d):
    return [
        (d * i, d * (k * k // i))
        for k in divisors(A)
        for i in divisors(k * k)
        if i <= k
    ]


def search(A, B):
    """Use B=t^2(s_1/d)(s_2/d) and d dividing B-A."""
    h = abs(B - A)
    for d in divisors(h):
        for t in range(1, isqrt(B) + 1):
            if gcd(t, d) > 1 or B % (t * t):
                continue
            p = B // (t * t)
            for l in divisors(p):
                s = d * l
                r = d * (p // l)
                if s < 4 or r < 4 or s % 2 or r % 2:
                    continue
                for D, E in discriminants(A, d):
                    if D == E and s > r:
                        continue
                    L = choices(D, s, d, h)
                    if not L:
                        continue
                    J = choices(E, r, d, h)
                    if not J:
                        continue
                    for T in L:
                        for U in J:
                            for W in matrices(A, d, T[0], U[0]):
                                N = flux(T, U, W, t, d)
                                if N:
                                    yield (T, U, W, t, d, N)


def gram(T, U, N, A, B):
    Q = glued(T)
    K = glued(U)
    F = fmpz_mat(3, 3, N)
    P = F * K * F.transpose() * Q
    for h, L in [(P, T), (F.transpose() * Q * F * K, U)]:
        _, _, g, x, y = L
        frame = fmpz_mat([[1, 0, -x], [0, 1, -y], [0, 0, g]])
        assert h * frame == frame * fmpz_mat([[A, 0, 0], [0, A, 0], [0, 0, B]])
    assert list(P.charpoly()) == [-A * A * B, A * A + 2 * A * B, -2 * A - B, 1]
    S = F.snf()
    return tuple(int(S[i, i]) for i in range(3))


def embed(Q):
    """Graph in U^3 with the identity minor on the first isotropic basis."""
    I = fmpz_mat(22, 3)
    for i in range(3):
        assert Q[i, i] % 2 == 0
        I[2 * i, i] = 1
        I[2 * i + 1, i] = Q[i, i] // 2
        for j in range(i + 1, 3):
            I[2 * i + 1, j] = Q[i, j]
    assert I.transpose() * H * I == Q
    return I


def verify_level(Q, R, N, ds):
    P = H * embed(Q) * N * embed(R).transpose() * H
    K = fmpz_mat(44, 44)
    for i, j in product(range(22), repeat=2):
        K[i, j + 22] = K[j + 22, i] = -P[i, j]
    S = K.snf()
    assert [int(S[i, i]) for i in range(44)] == [
        v for v in ds for _ in range(2)
    ] + 38 * [0]


def census(q):
    out = {}
    for A in range(1, q):
        B = 2 * (q - A)
        if B == A:
            continue
        for record in search(A, B):
            T, U, _W, _t, d, N = record
            ds = gram(T, U, N, A, B)
            pair = tuple(sorted((T[0], U[0])))
            assert B % 4 == 0
            out.setdefault((A, B, ds, d, pair), record)
    return out


def spectrum(q, data):
    levels = defaultdict(set)
    for A, B, ds, d, pair in data:
        levels[A, B].add(ds)
    print(
        "charge",
        q,
        "masses",
        len(levels),
        "with levels",
        sum(map(len, levels.values())),
        "period pairs",
        len({v[-1] for v in data}),
        "max denominator",
        max((v[3] for v in data), default=0),
    )
    for A, B in sorted(levels):
        for ds in sorted(levels[A, B]):
            key = next(k for k in data if k[:3] == (A, B, ds))
            T, U, _W, _t, _d, N = data[key]
            verify_level(glued(T), glued(U), fmpz_mat(3, 3, N), ds)
        if q == 24:
            print("  squares", A, B, "levels", sorted(levels[A, B]))


def main():
    assert __debug__
    surface = set()
    totals = []
    for q in range(1, 25):
        out = census(q)
        spectrum(q, out)
        surface.update(k[-1] for k in out)
        totals.extend((q, k) for k in out)
        if q == 24:
            assert {v[0] for v in out} == set(range(2, 24, 2)) - {16}
            assert len({v[:3] for v in out}) == 47
            print("charge 24 denominators", sorted({v[3] for v in out}))
            for i in (3, 4):

                def weight(key, i=i):
                    return key[3] if i == 3 else key[4][-1][0]

                key = max(out, key=weight)
                print("example", key, out[key])
    print("all charges, distinct unordered unoriented period pairs", len(surface))
    print("mass and level spectra", len({(q, k[:3]) for q, k in totals}))
    print("largest reduced entry", max(k[-1][-1][0] for q, k in totals))
    print("largest denominator", max(k[3] for q, k in totals))


if __name__ == "__main__":
    main()
