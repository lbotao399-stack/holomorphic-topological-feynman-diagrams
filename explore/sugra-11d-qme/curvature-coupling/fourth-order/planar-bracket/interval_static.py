"""The regulated 29-dimensional kite with two static denominators.

See interval_angles.md for the channels, their normalization, and the cut.
Polynomials are ordinary Taylor coefficients, beginning at z^0.
"""

from functools import cache, lru_cache
from math import factorial as fac

from flint import fmpq as Q
from flint import fmpq_poly as Poly

W = 16
Z = Poly([0, 1])
ONE = Poly([1])
NIL = Poly()
D = 29 + Z
q = D / 2
zero = (NIL,) * 7


@cache
def linear(a, b, den=False):
    if not a:
        assert b
        return (2 * ONE / b, -1) if den else (ONE * b / 2, 1)
    if den:
        return Poly([Q(2, a) * Q(-b, a) ** i for i in range(W)]), 0
    return Poly([a, b]) / 2, 0


@cache
def poch(a, b, k, den=False):
    """(a/2+b z/2)_k; return analytic polynomial and z-adic order."""
    if not k:
        return ONE, 0
    if k < 0:
        return poch(a + 2 * k, b, -k, not den)
    x, i = poch(a, b, k - 1, den)
    y, j = linear(a + 2 * k - 2, b, den)
    return (x * y).truncate(W), i + j


def rat(nums, dens, ex=0):
    """A ratio of shifted Gamma factors with the indicated extra power of z."""
    v = ONE
    for den, items in ((False, nums), (True, dens)):
        for a, b, k in items:
            u, p = poch(a, b, k, den)
            ex += p
            v = (v * u).truncate(W)
    assert ex >= 0, (nums, dens, ex)
    return v.left_shift(ex).truncate(W)


def mul(*args):
    v = ONE
    for r in args:
        v = (v * r).truncate(W)
    return v


@cache
def B(i, j):
    """ordinary integer bubble / X"""
    if i <= 0 or j <= 0:
        return NIL
    if i > j:
        return B(j, i)
    return (
        rat(
            [(-25, -1, i + j - 2), (27, 1, 1 - i), (27, 1, 1 - j)], [(54, 2, 2 - i - j)]
        )
        / fac(i - 1)
        / fac(j - 1)
    )


@cache
def S(i, sign, s):
    """G(i,q+sign*z+s)/Y"""
    if i <= 0:
        return NIL
    v = rat(
        [(2, 2 * sign, i + s - 1), (27, 1, 1 - i), (0, -2 * sign, -s)],
        [(29, 1 + 2 * sign, s), (27, 1 - 2 * sign, 1 - i - s)],
    ) / fac(i - 1)
    return mul(-v, rat([(27, -1, 1)], [(27, 3, 1)])) if sign == 1 else v


@cache
def C(h, f):
    """Contact(h,f)/[X pi cot(pi z/2)], contact = pi^2 delta(x0)delta(y0)."""
    if not h or not f:
        return NIL
    return (
        mul(
            D - 2,
            rat(
                [(-24, -1, h + f - 2), (26, 1, 1 - h), (26, 1, 1 - f)],
                [(52, 2, 2 - h - f)],
            ),
        )
        / fac(h - 1)
        / fac(f - 1)
    )


@cache
def AW(c, k, ex=0):
    """A_c * mu(lambda_c+2k+1)/X"""
    return mul(
        (q - 1) * (-1) ** (c + 1),
        rat([(30 - 2 * c, 1, k)], [(54, 2, 2 - c + k)], ex=ex),
    ) / fac(c - 1)


@cache
def V(h, f):
    """Regular and harmonic parts of the one-loop angular bubble.

    The regular part already includes one z.
    """
    if not f:
        return NIL, NIL
    if not h:
        return AW(f, -1, 1), NIL
    if f > 1:
        return tuple(
            (u - (D - 2 * h - f) * v / (f - 1)).truncate(W)
            for u, v in zip(V(h - 1, f), V(h, f - 1))
        )
    if h > 1:
        p, r = V(h - 1, 1)
        return ((Z * (D - 2) * B(h, 1) - (D - 2 - h) * p) / (h - 1)).truncate(W), (
            -r * (D - 2 - h) / (h - 1)
        ).truncate(W)
    return NIL, 2 - D


@cache
def ev(k):
    return rat([(1, 0, k)], [(29, 1, k)])


@cache
def az(c):
    """A_c / A_1"""
    return rat([], [(28, 1, 1 - c)]) * ((-1) ** (c - 1)) / fac(c - 1)


@cache
def zratio(b, c, k):
    j = k + 4 - b - c
    return mul(az(b), az(c), rat([(49, 2, j)], [(77, 3, j), (26, 1, 1), (26, 1, 1)]))


@cache
def rb():
    """Z*(cot^2-1) z/(g H)."""
    return mul(
        -(4**14) * (q - Q(3, 2)) ** 2 * (q - 1),
        rat([(1, 2, 24), (1, -1, 14)], [(27, 3, 25), (2, 1, 13)]),
    )


@cache
def zplus(s, c, k):
    """A_c A_{q+z+s} mu(lambda_c+lambda_{q+z+s}+2k)/X^2 / (g H/z)"""
    j = k - s - c + 1
    return mul(
        (-1) ** abs(s) * (-(4**13)) * (q - 1),
        az(c),
        rat(
            [(1, -1, 14), (2, -1, 12), (26, -1, j)],
            [(27, 3, 1), (1, -2, -s), (29, 3, s), (54, 0, j)],
            ex=1,
        ),
    ) / fac(26)


@cache
def powers(l, k):
    """<t^(2k+1) J(l,1)>/X."""
    if l == 0:
        return AW(1, k)
    if l == 1:
        return mul(
            (D - 2 + 2 * k + D - 2) * AW(2, k + 1) - B(1, 2) * (D + 2 * k) * ev(k + 1),
            rat([], [(52, 2, 1)]),
        ) / (k + 1)
    i = l - 1
    nxt = AW(2, k + 1) - sum((D - 2 - 2 * j) * powers(j, k + 1) for j in range(1, l))
    return (
        (
            -(D - 3 - i) * powers(i, k)
            + 2 * (i * B(l, 1) + B(i, 2)) * ev(k + 1)
            - 2 * nxt
        )
        / i
    ).truncate(W)


def combine(*rows):
    factors, columns = zip(*rows)
    return tuple(
        sum((a * v for a, v in zip(factors, values) if a and v), NIL).truncate(W)
        for values in zip(*columns)
    )


def base(l, b, special=False):
    return S(l, 1, b) if special else B(l, b)


@cache
def block(l, b, c, k, mode):
    """mode 0: 3 AJ - BH; 1: AJ - BH; 2: AJ at q+z+b, all t^(lambda_c+2k)."""
    if l == 0:
        if mode == 2:
            return NIL, NIL, zplus(b, c, k), NIL, NIL, NIL, NIL
        z = zratio(b, c, k)
        return NIL, NIL, mul(-z, rb()), NIL, NIL, z * 2 if not mode else NIL, NIL
    width = q + Z + b if mode == 2 else Poly([b])
    j = 1 if mode else 3
    a = 1 if mode == 2 else 0
    if l == 1:
        p = block(0, b + 1, c, k + 1, mode)
        r = [NIL] * 7
        r[a] = mul(j * base(1, b + 1, mode == 2), AW(c, k), Z if mode == 2 else ONE)
        h = D - 1 - 2 * c + 2 * k
        return combine(
            (
                mul(
                    2 * width,
                    D - 2 + h + D - 1 - 2 * width,
                    rat([], [(52, 2, 1), (58 - 4 * c + 4 * k, 2, 1)]),
                ),
                p,
            ),
            (
                -mul(
                    2 * width,
                    D - 1 + h,
                    rat([], [(52, 2, 1), (58 - 4 * c + 4 * k, 2, 1)]),
                ),
                r,
            ),
        )
    i = l - 1
    p = block(l - 1, b, c, k, mode)
    r = [NIL] * 7
    r[a] = mul(
        j * AW(c, k),
        i * base(l, b, mode == 2) + width * base(i, b + 1, mode == 2),
        Z if mode == 2 else ONE,
    )
    up = combine(
        (width, block(0, b + 1, c, k + 1, mode)),
        *((-(D - 1 - 2 * t - width), block(t, b, c, k + 1, mode)) for t in range(1, l)),
    )
    if b == 1 and mode != 2:
        return combine((-(D - 3 - i) / i, p), (Q(2, i), r), (Q(-2, i), up))
    w = D - 2 * i - width - 2
    if i == 13:
        rr = combine(
            ((i * (width - 1) - w * (D - 1 - i - 2 * width)) / i, p),
            (2 * w / i, r),
            (-2 * w / i, up),
        )
        assert all(not y[0] for y in rr), (l, b, c, k, mode, [y[0] for y in rr])
        return tuple(y.right_shift(1) for y in rr)
    v = rat([], [(52 - 4 * i, 2, 1)]) / i
    return combine(
        (mul(i * (width - 1) - w * (D - 1 - i - 2 * width), v), p),
        (mul(2 * w, v), r),
        (-mul(2 * w, v), up),
    )


@cache
def master(k):
    """The k-th even moment of the unshifted product."""
    if not k:
        return (NIL,) * 6 + (ONE,)
    r = [NIL] * 7
    r[0] = mul(B(1, 2) * 3, powers(1, k - 1))
    v = rat([], [(50 - 4 * k, 2, 1)])
    return combine(
        (-(2 * k - 1) * v, master(k - 1)), (-4 * v, r), (4 * v, block(1, 1, 2, k, 0))
    )


@cache
def mix(l, h, k):
    """The even bubble product with b=c=1 and axial power 2k."""
    if l < h:
        return mix(h, l, k)
    if not h:
        return block(l, 1, 1, k, 0)
    if l == 1:
        return master(k)
    i = l - 1
    direct = [NIL] * 7
    direct[0] = mul(6 * (i * B(l, 1) + B(i, 2)), powers(h, k))
    return combine(
        (-(D - 3 - i) / i, mix(i, h, k)),
        (Q(1, i), direct),
        (Q(-2, i), block(h, 1, 2, k + 1, 0)),
        *((2 * (D - 2 - 2 * j) / i, mix(j, h, k + 1)) for j in range(1, l)),
    )


@cache
def inv(t, w):
    return Poly([(-1) ** i * t ** (w - i - 1) for i in range(w)], t**w)


def finish(den, row, w, key):
    if den:
        assert w <= W
        return tuple((r * inv(den, w)).truncate(w) if r else NIL for r in row)
    assert all(not r[0] for r in row), (key, [r[0] for r in row])
    return tuple(r.right_shift(1).truncate(w) if r else NIL for r in row)


def shifted(v, w):
    assert w <= W
    return tuple(
        (r.left_shift(x).truncate(w) if r else NIL)
        for r, x in zip(v, (2, 1, 0, 1, 0, 2, 0))
    )


def opposite(r, j):
    return tuple(-v if v else NIL for v in r) if j else r


@lru_cache(maxsize=85000)
def K(l, b, h, c, f, w):
    # z^2*ordinary / X^2, in same channels
    if not (l or b) or not (h or c):
        return zero
    if not f:
        return shifted((mul(B(l, b), B(h, c)), NIL), w) + (NIL,) * 5
    if not c:
        return shifted((NIL, mul(B(h, f), S(b, -1, l + h + f - 29))), w) + (NIL,) * 5
    if not h:
        return shifted((NIL, mul(B(c, f), S(l, -1, b + c + f - 29))), w) + (NIL,) * 5
    if not l or not b or l + b < h + c:
        return K(h, c, l, b, f, w)
    den = 29 - 2 * f - l - b
    t = w + (not den)
    a = K(l + 1, b, h, c, f - 1, t)
    r = K(l + 1, b, h - 1, c, f, t)
    s = K(l, b + 1, h, c, f - 1, t)
    u = K(l, b + 1, h, c - 1, f, t)
    return (
        finish(
            den,
            [l * (a[j] - r[j]) + b * (s[j] - u[j]) for j in range(2)],
            w,
            (l, b, h, c, f),
        )
        + (NIL,) * 5
    )


@lru_cache(maxsize=110000)
def static(l, b, h, c, f, j, w):
    """Coefficients of z^2 K_j / X^2 for j = 0 (symmetric), 1 (antisymmetric).

    The seven analytic basis entries are specified in interval_angles.md.
    w is the number of requested Taylor coefficients.
    """
    if not c:
        if not h and not f:
            return zero
        x, y = V(h, f)
        if j:
            a, v = V(f, h)
            x += 2 * a
            y += 2 * v
        else:
            x *= 3
            y *= 3
        t = S(b, -1, l + h + f - 28)
        return (
            NIL,
            mul(x, t).truncate(w),
            NIL,
            mul(Z, y, t).truncate(w),
            -mul(C(h, f), t).truncate(w),
            NIL,
            NIL,
        )
    if not b or (not l and h) or (f and h and l and l + b < h + c):
        return opposite(static(h, c, l, b, f, j, w), j)
    if not f:
        if not h:
            assert w < W  # at most one order lost at index 13 in block()
            v = shifted(block(l, b, c, 0, j), w)
            if j:
                v = tuple(
                    (r + 2 * t).truncate(w)
                    for r, t in zip(v, block(l, 28 - l - b - c, c, 0, 2))
                )
            return v
        if b > 1:
            r = static(l - 1, b, h, c, 0, j, w)
            s = static(l, b - 1, h, c, 0, j, w)
            v = K(l, b - 1, h, c, 1, w) if j else zero
            return tuple(
                (x - ((D - 2 * l - b) * y + 2 * (D - 2) * z) / (b - 1)).truncate(w)
                for x, y, z in zip(r, s, v)
            )
        if c > 1:
            return opposite(static(h, c, l, b, f, j, w), j)
        if not j:
            return shifted(mix(l, h, 0), w)
        if l > h:
            return opposite(static(h, c, l, b, f, j, w), j)
        if l == h:
            return zero
        # Crossed angle at f=0, b=c=1. Approach equal l and h from below.
        a = 3 * q - 3 - l - h
        p = static(l, 1, h - 1, 1, 0, 1, w)
        r = static(l + 1, 0, h - 1, 1, 0, 1, w)
        s = static(l, 1, h, 0, 0, 1, w)
        z = K(l + 1, 1, h, 1, 0, w)
        u = static(l + 1, 1, h - 1, 1, 0, 1, w) if h > l + 1 else zero
        numer = [
            (
                (h - 1 - l) * a * P
                + l * a * R
                - (h - 1) * a * S
                + (D - 2) * (l + h - 1) * Z0
                + l * (D - 3 - 2 * l - a) * U
            )
            for P, R, S, Z0, U in zip(p, r, s, z, u)
        ]
        factor = (
            rat([], [(25 - 2 * l + 2 * h, 1, 1)])
            * (-1)
            / ((h - 1) * (2 if h == l + 1 else 1))
        )
        return tuple((v * factor).truncate(w) for v in numer)
    if not h:
        den = 28 - 2 * f - c
        t = w + (not den)
        r = static(l, b, h, c + 1, f - 1, j, t)
        s = static(l, b - 1, h, c + 1, f, j, t)
        z = K(l, b, h + 1, c, f, t)
        numer = [
            c * (R - S) + (D - 2) * (1 if j else 3) * Z0 for R, S, Z0 in zip(r, s, z)
        ]
    else:
        den = 28 - 2 * f - l - b
        t = w + (not den)
        u = static(l + 1, b, h, c, f - 1, j, t)
        v = static(l + 1, b, h - 1, c, f, j, t)
        r = static(l, b + 1, h, c, f - 1, j, t)
        s = static(l, b + 1, h, c - 1, f, j, t)
        z = K(l + 1, b, h, c, f, t)
        numer = [
            l * (U - V) + b * (R - S) + (D - 2) * (-1 if j else 3) * Z0
            for U, V, R, S, Z0 in zip(u, v, r, s, z)
        ]
    return finish(den, numer, w, (l, b, h, c, f, j))


def alternate(l, b, h, c, f, j):
    """The reflected top reduction. Evaluate both directions even at a zero pivot."""
    if l + b >= h + c:
        l, b, h, c = h, c, l, b
        sign = (-1) ** j
    else:
        sign = 1
    den = 28 - 2 * f - l - b
    t = 3 + (not den)
    u = static(l + 1, b, h, c, f - 1, j, t)
    v = static(l + 1, b, h - 1, c, f, j, t)
    r = static(l, b + 1, h, c, f - 1, j, t)
    s = static(l, b + 1, h, c - 1, f, j, t)
    z = K(l + 1, b, h, c, f, t)
    numer = [
        sign * (l * (U - V) + b * (R - S) + (D - 2) * (-1 if j else 3) * Z0)
        for U, V, R, S, Z0 in zip(u, v, r, s, z)
    ]
    return finish(den, numer, 3, (l, b, h, c, f, j))
