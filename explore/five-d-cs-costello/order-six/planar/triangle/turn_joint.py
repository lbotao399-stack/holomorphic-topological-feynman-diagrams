"""Every joint face-area moment of a marked turn with two final vertices."""

import json
from hashlib import sha256
from itertools import product, combinations_with_replacement
from collections import Counter
from functools import cache
from fractions import Fraction as Q
from math import factorial as fac, comb, prod
import sympy as sy
from fixed_marked import split, beta_ratio, transition, bare, rise
from turn_marked import S, harmonic, PI2
from turn_terminal import rep


def beta(a, b):
    return Q(fac(a - 1) * fac(b - 1), fac(a + b - 1))


def shift(a, b):
    assert a >= b and int(a - b) == a - b, (a, b)
    return [b + i for i in range(int(a - b))]


def rat(top, bottom, half=None):
    B = half is None
    # sum rational or rational times B_n
    tops = Counter(top) - Counter(bottom)
    bots = Counter(bottom) - Counter(top)
    T = tuple(tops.elements())
    D = tuple(bots.elements())
    assert len(D) - len(T) >= (1 if B else 2)
    q = Q()
    pi = Q()
    tot = Q()
    for j, c in bots.items():
        a = Q(prod(x - j for x in T), prod(x - j for x in D if x != j))
        assert j > 0
        if c == 2:
            assert not B and j.denominator == 1
            q -= a * sum(Q(1, i * i) for i in range(1, int(j)))
            pi += a / 6
            a *= sum(Q(1, x - j) for x in T) - sum(Q(1, x - j) for x in D if x != j)
        else:
            assert c == 1
        tot += a
        if B:
            if j.denominator == 1:
                u, v = S(int(j))
                q += a * u
                pi += a * v
            else:
                assert j >= Q(5, 2)
                s = Q(4, 9)
                r = Q(5, 2)
                while r < j:
                    s = ((2 * r - 3) * (s - Q(2, 3 * r)) + Q(4, 3)) / (2 * r)
                    r += 1
                q += a * s
        elif j.denominator == 1:
            q -= a * harmonic(int(j) - 1)
        else:
            half[j] = a
    assert B or not tot
    return q, pi


@cache
def angular(A, B, F, G, D):
    assert min(A, B, F, G, D) > 0
    a, b = sorted([A, B])
    E = (a + b - F - 1) // 2
    assert 2 * E == a + b - F - 1 and E > 0
    C = (a + b + 1) // 2
    J0 = Q(1, 2) + (a + b) // 2
    L = Q(A + B + F + G + 2, 2)
    assert L.denominator == 2
    T = shift(a, 1) + shift(b, C)
    N = shift(2 * D, D)
    assert D - E >= 3
    # First H term
    H0 = Q(
        fac(F) * prod(shift(Q(G + 1, 2), Q(1, 2))) * fac(E - 1),
        2 ** (F + 2) * prod(shift(L, Q(1, 2))),
    )
    t = T + shift(E, 1)
    n = N + shift(J0, Q(5, 2))
    result = [x * H0 * Q(3, 2) * Q(prod(n), prod(t)) for x in rat(t, n)]
    poles = Counter()
    for j in range(F + 1):
        k = F - j
        I = E + (k + 1) // 2
        J = E + Q(1, 2) + k // 2
        R = int(L - j - Q(1, 2))
        q = Q(comb(F, j) * fac(j), 2 ** (j + 1) * prod(shift(L, L - j - 1))) * beta(
            G + F - j + 1, 2 * E + k
        )
        d = N + shift(J0, J) + shift(R, I)
        scale = q * Q(prod(d), prod(T))
        half = {}
        for r, v in enumerate(rat(T, d, half)):
            result[r] -= scale * v
        for j, v in half.items():
            poles[j] += scale * v
    assert not any(poles.values())
    return tuple(
        x
        * beta(A, B)
        * Q(2 * prod(shift(L, Q(1, 2))), prod(shift(D + Q(1, 2), Q(1, 2))))
        for x in result
    )


@cache
def deriv(j, z):
    # Coefficients indexed by powers of the Gaussian variable.
    # Negative derivative orders integrate from t to infinity.
    if j < 0:
        a = Counter()
        f = -j
        for b in range(f):
            c = Q(comb(f - 1, b) * fac(f + b - 1), fac(f - 1) * 4**b)
            a[-f - b] += c
            if z == 0:
                a[-f - b - 1] += c * Q(f + b, 2)
        return a
    a = {0: Q(1)}
    for i in range(j):
        b = Counter()
        for k, v in a.items():
            b[k + 1] += v
            if z + 2 * i - k:
                b[k] += v * (Q(z, 2) + i - Q(k, 2))
        a = b
    return a


@cache
def term(p, ell, e, q, r, v, i, j, k, w):
    # The monomial xi^q s^r U^v X^i y^j z^k T^w.
    a = Q(p, 2)
    kapp = a + ell + Q(7, 2) - e
    prefix = (
        Q(4 * fac(v), (q + 2) * fac(w + 2))
        * a
        * kapp
        / (prod(a + x for x in range(e)) * prod(kapp + x for x in range(e)))
    )
    res = [Q()] * 2
    M = ell - r - v
    assert M >= 0 and e - v <= w - i - j - k <= e + r
    for d in range(M + 1):
        c = comb(M, d) * prod(Q(p + 7, 2) + r + v + a for a in range(d, M))
        for u, x in deriv(j, 0).items():
            for b, y in deriv(k, 1).items():
                corr = b - 2 * k
                T = angular(
                    p + 4 + 2 * r + u + 2 * d,
                    p + b + 2 * d + 2 * e,
                    2 * (w - i - j) + u + corr + 1,
                    2 * i + 2,
                    p + ell + d + 4,
                )
                for a, g in enumerate(T):
                    res[a] += g * x * y * c * prefix
    return tuple(res)


Qx, Sx, U, X, Y, Z, T, E, P = sy.symbols("q s u X y z t e p")
faces = [
    (Y + Sx * Z) * T,
    ((1 - Qx) * (X + Z - Sx * Z) + Qx * Z * U) * T,
    Qx * Sx * P,
    Qx * Sx * (X - 1) * T,
    Qx * X * U * T,
]
shifts = [Qx * (Sx * P + E), ((1 - Qx) * (Sx * P + E) + U)]


@cache
def child(p, ell, eb, ec, row):
    # P and E are 1/y and 1/z. Use ordinary positive polynomial powers.
    out = [Q()] * 2
    for (q, r, v, i, j, k, w, f, h), n in sy.Poly(
        prod(g**a for g, a in zip(faces + shifts, row + (eb, ec))),
        Qx,
        Sx,
        U,
        X,
        Y,
        Z,
        T,
        E,
        P,
    ).terms():
        for a, c in enumerate(term(p, ell, eb + ec, q, r, v, i, j - h, k - f, w)):
            out[a] += int(n) * c
    return out


def join(side, row):
    assert (
        len(side) % 2 == 0 and len(side) > 0 and len(row) == 5 and min(side + row) >= 0
    )
    # Select shifts, assign remaining powers, then mix the beta indices.
    d = tuple(sum(side[i : i + 2]) for i in range(0, len(side), 2)) + (sum(row) + 2,)
    p = len(d) - 1
    a = Q(p, 2)
    res = [Q()] * 2
    for sh in product(*(range(x + 1) for x in side)):
        weight = prod(comb(x, y) for x, y in zip(side, sh))
        rem = tuple(x - y for x, y in zip(side, sh))
        eb, ec = sum(sh[::2]), sum(sh[1::2])
        e = eb + ec
        for D, x in split(rem[::2]).items():
            for E, y in split(rem[1::2]).items():
                g = tuple(r + s for r, s in zip(D, E))
                u = (
                    weight
                    * x
                    * y
                    * bare(p)
                    * rise(a, e)
                    * rise(p, sum(d[1:]))
                    / prod(rise(3, d[i] + d[i + 1]) for i in range(p - 1))
                )
                mix = {0: Q(1)}
                ell = 0
                for i in range(1, p):
                    ell += d[i - 1] - g[i - 1]
                    b = Q(i, 2)
                    z = sum(d[i + 1 :])
                    u *= beta_ratio(b, Q(5, 2), ell, d[i]) * beta_ratio(
                        p - b, 3, z, d[i - 1] + d[i]
                    )
                    nxt = Counter()
                    for j, w in mix.items():
                        for t, v in enumerate(
                            transition(b + ell, p - b + z, Q(5, 2) + d[i], j + g[i - 1])
                        ):
                            nxt[t] += v * w
                    mix = nxt
                for j, w in mix.items():
                    r = d[-1] + d[-2]
                    h = r + ell + j
                    z = (
                        u
                        * w
                        * rise(p + Q(5, 2), h)
                        / (rise(a + 3, r) * rise(a + Q(5, 2), h - e))
                    )
                    for n, v in enumerate(child(p, h - 2, eb, ec, row)):
                        res[n] += z * v
    return tuple(res)


def identity():
    w, P0, X0, t = sy.symbols("w P0 X0 time")
    k = w / (w + P0)
    b = w + (1 - w) * k
    beta = k * (1 - b) / (b * (1 - k))
    x = beta * t + (1 - beta) * X0
    y = (1 - beta) * (1 - X0) * Qx
    u = w * X0
    v = w * (1 - X0)
    s = (1 - w) * t + u
    l = P0 * u * v / w
    sub = {
        X: s / u,
        Y: s / v,
        Z: s / l,
        E: l / s,
        P: v / s,
        U: 1 - s - v,
        Sx: s,
        T: 1 / (s / u + s / v + s / l),
    }
    old = [
        x,
        1 - x - y,
        b * y,
        (1 - b) * t * y,
        (1 - b) * (1 - t) * y,
        b * b * x * y / (k * s),
        (b * b * x * (1 - x - y) / k + (1 - b) ** 2 * t * (1 - t) / (1 - k)) / s,
    ]
    for g, h in zip(faces + shifts, old):
        assert sy.factor(g.subs(sub) - h) == 0


def test(p, degree):
    nfaces = 2 * p + 5
    digest = sha256()
    rows = {}
    for degree0 in range(degree + 1):
        for labels in combinations_with_replacement(range(nfaces), degree0):
            row = tuple(labels.count(j) for j in range(nfaces))
            x = rows[labels] = join(row[:-5], row[-5:])
            assert min(x[0] + t * x[1] for t in PI2) > 0
            digest.update(f"{labels} {x[0]} {x[1]}\n".encode())
    for labels, x in rows.items():
        if len(labels) < degree:
            pieces = [rows[tuple(sorted(labels + (j,)))] for j in range(nfaces)]
            assert tuple(map(sum, zip(*pieces))) == x
    for m in range(8):
        assert join((0,) * (2 * p), (0, 0, 0, 0, m)) == rep(p, m)
    s2 = tuple(map(sum, zip(*(rows[(j, j)] for j in range(nfaces)))))
    return dict(
        h=p + 2,
        degree=degree,
        count=len(rows),
        sha256=digest.hexdigest(),
        positive_single=[str(c) for c in rows[()]],
        positive_S2=[str(c) for c in s2],
    )


def run():
    identity()
    tests = [test(p, 4) for p in [1, 2, 3, 4]]
    # Force negative original gamma shape in the last prefix slot.
    for p in (2, 4):
        a = (7,) + (0,) * (2 * p + 4)
        expected = join(a[:-5], a[-5:])
        pieces = [a[:i] + (g + 1,) + a[i + 1 :] for i, g in enumerate(a)]
        assert tuple(map(sum, zip(*(join(x[:-5], x[-5:]) for x in pieces)))) == expected
    d4 = [6 * Q(c) for c in tests[1]["positive_S2"]]
    d6 = [-6 * Q(c) for c in tests[3]["positive_single"]]
    s = [b - a / 40 for a, b in zip(d4, d6)]
    prior = [-Q(48759652769, 839091052800000), Q(95822891, 16738231910400)]
    return dict(
        moments=tests,
        D4_S2=list(map(str, d4)),
        D6_1=list(map(str, d6)),
        U6_turn=list(map(str, s)),
        U6_fixed_and_turn=[str(a + b) for a, b in zip(s, prior)],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
