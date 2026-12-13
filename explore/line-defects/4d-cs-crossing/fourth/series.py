"""Exact Taylor and projective shells for the two trees at order four.

A shell has one fixed total binomial degree. The optional order tuple is an
increasing order of edge indices. If omitted, sum all orders by subset recursion.
See series.md for the nested summations.
"""

from functools import cache, lru_cache
from itertools import permutations
from math import factorial
import json
import sympy as s

try:
    from flint import fmpq as Q
except ImportError:
    from fractions import Fraction as Q

import path as pg
import paired as mix


@cache
def _poly(poly, edges):
    return tuple((e, int(c)) for e, c in s.Poly(poly, *edges).terms() if c)


@lru_cache(maxsize=256)
def _powers(polys):
    if len(polys) == 1:
        return polys[0]
    product = {}
    for a, c in _powers(polys[:-1]):
        for b, d in polys[-1]:
            e = tuple(i + j for i, j in zip(a, b))
            product[e] = product.get(e, 0) + c * d
    return tuple((e, v) for e, v in product.items() if v)


@cache
def _subsets(N):
    # The integer mask is small, and removing one bit decreases it.
    return tuple(
        tuple(mask ^ (1 << j) for j in range(N) if mask >> j & 1) for mask in range(1 << N)
    )


@lru_cache(maxsize=4096)
def _degrees(exp):
    out = [0]
    for i in exp:
        out += [a + i for a in out]
    return tuple(out)


@cache
def _minima(poly):
    assert all(c == 1 for e, c in poly)
    return tuple(map(min, zip(*(_degrees(e) for e, c in poly))))


@lru_cache(maxsize=2048)
def _base(N, den):
    # Twice the valuation before inserting numerator monomials, in log volume.
    value = [4 * len(sub) for sub in _subsets(N)]
    for P, b in den:
        value = [t - b * d for t, d in zip(value, _minima(P))]
    return tuple(value)


def _integrate(numerator, den, order):
    """Exactly integrate the Laurent monomials, including the log volume weights."""
    N = len(numerator[0][0][0])
    base = _base(N, den)
    smaller = _subsets(N)
    if order is not None:
        assert sorted(order) == list(range(N))
        pref = []
        mask = 0
        for e in order[:-1]:
            mask += 1 << e
            pref.append(mask)
    ans = Q(0)
    for powers, coeff in _powers(numerator):
        deg = _degrees(powers)
        assert base[-1] + 2 * deg[-1] == 0  # Homogeneity in the scale variable.
        if order is not None:
            val = Q(coeff)
            for S in pref:
                b = base[S] + 2 * deg[S]
                assert b > 0
                val *= Q(2, b)
        else:
            vals = [Q(coeff)]
            for S in range(1, len(smaller) - 1):
                b = base[S] + 2 * deg[S]
                assert b > 0
                vals.append(Q(2, b) * sum(vals[x] for x in smaller[S]))
            val = sum(vals[x] for x in smaller[-1])
        ans += val
    return ans


def _indices(depth, N):
    """All multiindices of length N and total degree at most depth."""
    if not N:
        yield ()
        return
    for a in range(depth + 1):
        for b in _indices(depth - a, N - 1):
            yield (a,) + b


def _rising(b, d):
    """(b/2)_d/d!"""
    out = Q(1)
    for j in range(d):
        out *= Q(b + 2 * j, 2 + 2 * j)
    return out


@lru_cache(maxsize=512)
def _shell(numerator, den, depth, order):
    """Depth coefficient in the product over normalized denominator powers."""
    assert depth >= 0
    scalar = s.prod(s.Integer(len(P)) ** (-s.Rational(b, 2)) for P, b in den)
    total = sum(b for P, b in den)
    value = Q(0)
    for k in _indices(depth, len(den)):
        t = sum(k)
        coeff = (-1) ** t * _rising(total + 2 * t, depth - t)
        shifted = []
        num = numerator
        for (P, b), n in zip(den, k):
            coeff *= _rising(b, n) / len(P) ** n
            num += (P,) * n
            shifted.append((P, b + 2 * n))
        value += coeff * _integrate(num, tuple(shifted), order)
    return scalar * s.Rational(int(value.numerator), int(value.denominator))


def _sum_parts(parts, edges, depth, order):
    ans = 0
    for coeff, num, den in parts:
        if coeff:
            numerator = tuple(_poly(P, edges) for P in num)
            denominator = tuple((_poly(P, edges), int(b)) for P, b in den if b)
            if all(numerator):
                ans += coeff * _shell(numerator, denominator, depth, order)
    return s.expand(ans)


def _path_parts(i, j, m, n):
    if not pg.R:
        pg.check_algebra()
    u, v, p, w = s.symbols("u1 u2 pstar omega")
    for (a, b, d, h), coeff in s.Poly(pg.term(m, n, u, v, p, w), u, v, p, w).terms():
        assert 0 <= h <= 1
        num = (
            (pg.D,) * (1 - h)
            + (pg.nu,) * h
            + (-pg.F[i],) * a
            + (pg.F[j],) * b
            + (pg.Rpair[i, j],) * d
        )
        den = (
            (pg.G, 6 - 2 * h),
            (pg.R[i], 1 + a + d),
            (pg.R[j], 1 + b + d),
            (pg.b1 * pg.b2 * pg.Delta, a + b + 2 * h),
        )
        yield coeff, num, den


def path_value(i, j, tau, m, n, cosine, depth, order=None):
    """All constants included except color and hbar^4/z^4. Indices as in path.md."""
    assert {i, j} < {0, 1, 2} and i != j and tau in (-1, 1) and min(m, n) >= 0
    c = s.sympify(cosine)
    if not c and m:
        return s.S.Zero
    t = _sum_parts(_path_parts(i, j, m, n), pg.conductances, depth, order)
    return s.expand(3 * s.sqrt(1 - c**2) * (-2 * tau * c) ** m * t / (8 * s.pi**3 * factorial(m)))


def _paired_parts(i, j, r, t, l, m, n, c):
    p, q, a, b, d, e, x1, x2, y1, y2, w = variables = s.symbols(
        "p0 q0 f00 f01 f10 f11 X1 X2 Y1 Y2 eta"
    )
    U, V = mix.gaps(i, j), mix.gaps(r, t)
    delta = s.Matrix([[-1, 1, 0]])
    X = delta * U
    Y = delta * V
    F = U.T * mix.F * V
    # Put the constant coefficients of the linear forms into the Taylor polynomial.
    term = mix.term(
        (l, m, n),
        p,
        q,
        s.Matrix([[a, b], [d, e]]),
        (X[0] * x1, X[1] * x2),
        (Y[0] * y1, Y[1] * y2),
        w,
        c,
    )
    for (P, Q1, aa, ab, ba, bb, s1, s2, t1, t2, h), coeff in s.Poly(term, *variables).terms():
        assert 0 <= h <= 1
        num = (
            (mix.D,)
            + (mix.G,) * (1 - h)
            + (mix.a * mix.b * mix.c * mix.d,) * h
            + (-mix.A[i, j],) * P
            + (-mix.B[r, t],) * Q1
            + (F[0, 0],) * aa
            + (F[0, 1],) * ab
            + (F[1, 0],) * ba
            + (F[1, 1],) * bb
        )
        den = (
            (mix.Z, 6 - 2 * h),
            (mix.A[i, i], 1 + P + aa + ab + s1),
            (mix.A[j, j], 1 + P + ba + bb + s2),
            (mix.B[r, r], 1 + Q1 + aa + ba + t1),
            (mix.B[t, t], 1 + Q1 + ab + bb + t2),
        )
        yield coeff, num, den


def paired_value(i, j, r, t, l, m, n, cosine, depth, order=None):
    """All constants included except color and hbar^4/z^4. Indices as in paired.md."""
    assert {i, j, r, t} <= {0, 1, 2} and i != j and r != t and min(l, m, n) >= 0
    c = s.sympify(cosine)
    if not c and n:
        return s.S.Zero
    y = _sum_parts(_paired_parts(i, j, r, t, l, m, n, c), mix.edges, depth, order)
    return s.expand(3 * s.sqrt(1 - c**2) * y / (2 * s.pi**3))


def _bound(parts, edges, after=None):
    """Absolute integral bound, optionally omitting binomial degrees <= after."""
    out = 0
    for coeff, num, den in parts:
        if not coeff:
            continue
        numerator = tuple(_poly(P, edges) for P in num)
        denominator = tuple((_poly(P, edges), int(b)) for P, b in den if b)
        if not all(numerator):
            continue
        terms = tuple((e, abs(c)) for e, c in _powers(numerator))
        if not terms:
            continue
        q = _integrate((terms,), denominator, None)
        value = s.Rational(int(q.numerator), int(q.denominator))
        if after is not None:
            assert after >= 0
            M = max(len(P) for P, b in denominator)
            value *= s.Rational(2 * M - 1, 2 * M) ** (after + 1)
            for P, b in denominator:
                value *= s.Rational(2 * M - 1, 2 * M - len(P)) ** s.Rational(b, 2)
        out += abs(coeff) * value
    return out


def path_depth_tail(i, j, m, n, cosine, after):
    """Absolute error of keeping depths 0 through after at one Taylor index."""
    c = s.sympify(cosine)
    q = _bound(_path_parts(i, j, m, n), pg.conductances, after)
    return 3 * s.sqrt(1 - c**2) * (2 * abs(c)) ** m * q / (8 * s.pi**3 * factorial(m))


def paired_depth_tail(i, j, r, t, l, m, n, cosine, after):
    c = s.sympify(cosine)
    q = _bound(_paired_parts(i, j, r, t, l, m, n, c), mix.edges, after)
    return 3 * s.sqrt(1 - c**2) * q / (2 * s.pi**3)


def _gaussian_bound(cosine, after):
    c = abs(s.sympify(cosine))
    assert after >= 0
    h = 1 + (1 - c) / 4
    d = 1 - h * c - (h - 1)
    return c, h, d, h ** (-after - 1)


def path_tail(i, j, cosine, after):
    """Absolute error of omitting m+n > after, all projective depths included."""
    if not pg.R:
        pg.check_algebra()
    B = pg.b1 * pg.b2 * pg.Delta
    c, h, d, decay = _gaussian_bound(cosine, after)
    parts = []
    for v, w in ((i, j), (j, i)):
        num = (pg.D, pg.F[v])
        den = ((pg.G, 6), (pg.R[v], 2), (pg.R[w], 1), (B, 1))
        parts.append((1 + (1 + (h * c) ** 2) / d, num, den))
    den = ((pg.G, 4), (pg.R[i], 1), (pg.R[j], 1), (B, 2))
    parts.append((2 * h * c, (pg.nu,), den))
    q = _bound(parts, pg.conductances)
    return 3 * s.sqrt(1 - c**2) * decay * q / (64 * s.pi**2 * d**2)


def paired_tail(i, j, r, t, cosine, after):
    """Absolute error of omitting l+m+n > after, all projective depths included."""
    c, h, d, decay = _gaussian_bound(cosine, after)
    aa = [mix.A[v, v] for v in (i, j)]
    bb = [mix.B[v, v] for v in (r, t)]
    den = tuple((P, 1) for P in aa + bb)
    parts = [(c * s.pi**2 / (32 * d**2), (mix.D, mix.G), den + ((mix.Z, 6),))]
    for v in sorted({i, j} - {2}):
        for w in sorted({r, t} - {2}):
            extra = ((mix.Z, 4), (mix.A[v, v], 1), (mix.B[w, w], 1))
            parts.append(
                (
                    (1 - c**2) * s.pi / (16 * d**3),
                    (mix.D, mix.a * mix.b * mix.c * mix.d),
                    den + extra,
                )
            )
    return 3 * s.sqrt(1 - c**2) * decay * _bound(parts, mix.edges) / (2 * s.pi**3)


def check_bounds():
    c = s.Rational(3, 5)
    p = path_depth_tail(1, 2, 0, 0, 0, 0)
    q = paired_depth_tail(0, 1, 0, 1, 0, 0, 0, 0, 0)
    assert p > abs(path_value(1, 2, 1, 0, 0, 0, 1)) > 0
    assert q > abs(paired_value(0, 1, 0, 1, 0, 0, 0, 0, 1)) > 0
    a = path_tail(1, 2, c, 15)
    b = paired_tail(0, 1, 0, 1, c, 15)
    assert s.expand(11 * a - 10 * path_tail(1, 2, c, 14)) == 0
    assert s.expand(11 * b - 10 * paired_tail(0, 1, 0, 1, c, 14)) == 0
    return dict(binomial_after_zero=[str(p), str(q)], angular_after_fifteen=[str(a), str(b)])


def check_simplex():
    # Dirichlet volume with edge exponents 2. Compute the same shell directly
    # on the cube where the largest edge is one. Its angular order is immaterial.
    checked = []
    for N in (6, 7):
        edges = s.symbols("e0:" + str(N))
        num = (_poly(s.S.One, edges),)
        den = ((_poly(sum(edges), edges), 4 * N),)
        for d in range(4):
            actual = _shell(num, den, d, None)
            poly = (1 - (1 + sum(edges[:-1])) / N) ** d
            cube = sum(c / s.prod(v + 2 for v in a) for a, c in s.Poly(poly, *edges[:-1]).terms())
            expected = N * s.binomial(2 * N + d - 1, d) * cube / N ** (2 * N)
            assert actual == expected
            assert actual == factorial(N) * _shell(num, den, d, tuple(range(N)))
            checked.append([N, d, str(actual)])
    return checked


def _point(parts, sub):
    val = 0
    for coeff, num, den in parts:
        val += (
            coeff
            * s.prod(p.subs(sub) for p in num)
            / s.prod(p.subs(sub) ** s.Rational(b, 2) for p, b in den)
        )
    return s.expand(val)


def check_dictionary():
    # Evaluate the formal monomials before any binomial expansion, then compare
    # directly with the normalized Gaussian matrices at unequal conductances.
    if not pg.R:
        pg.check_algebra()
    c = s.Rational(3, 5)
    checks = 0
    sub = dict(zip(pg.conductances, (2, 3, 5, 7, 11, 13, 17)))
    for i, j in permutations(range(3), 2):
        B = (pg.b1 * pg.b2 * pg.Delta).subs(sub)
        A, C = pg.R[i].subs(sub), pg.R[j].subs(sub)
        D, G = pg.D.subs(sub), pg.G.subs(sub)
        u, v = -pg.F[i].subs(sub) / s.sqrt(A * B), pg.F[j].subs(sub) / s.sqrt(C * B)
        p = pg.Rpair[i, j].subs(sub) / s.sqrt(A * C)
        w = pg.nu.subs(sub) * G / (D * B)
        for m, n in ((0, 0), (1, 0), (2, 1)):
            expected = pg.term(m, n, u, v, p, w) * D / (G**3 * s.sqrt(A * C))
            assert s.expand(_point(_path_parts(i, j, m, n), sub) - expected) == 0
            checks += 1
    sub = dict(zip(mix.edges, (2, 3, 5, 7, 11, 13)))
    A, B, F = (a.subs(sub) for a in (mix.A, mix.B, mix.F))
    D, G, Z = (a.subs(sub) for a in (mix.D, mix.G, mix.Z))
    eta = 2 * 3 * 5 * 7 * Z / G
    delta = s.Matrix([[-1, 1, 0]])
    for i, j in ((0, 1), (2, 1), (0, 2)):
        L = mix.gaps(i, j) * s.diag(1 / s.sqrt(A[i, i]), 1 / s.sqrt(A[j, j]))
        for r, t in permutations(range(3), 2):
            H = mix.gaps(r, t) * s.diag(1 / s.sqrt(B[r, r]), 1 / s.sqrt(B[t, t]))
            for indices in ((0, 0, 0), (1, 1, 1)):
                args = (
                    (L.T * A * L)[0, 1],
                    (H.T * B * H)[0, 1],
                    L.T * F * H,
                    delta * L,
                    delta * H,
                    eta,
                    c,
                )
                expected = (
                    mix.term(indices, *args)
                    * D
                    * G
                    / (Z**3 * s.sqrt(A[i, i] * A[j, j] * B[r, r] * B[t, t]))
                )
                actual = _point(_paired_parts(i, j, r, t, *indices, c), sub)
                assert s.expand(actual - expected) == 0
                checks += 1
    return checks


def check_values():
    leading_path = []
    for i, j in ((1, 2), (1, 0), (0, 2)):
        a = path_value(i, j, 1, 0, 0, 0, 0)
        assert path_value(j, i, 1, 0, 0, 0, 0) == -a
        leading_path.append(str(a))
    assert leading_path[1] == leading_path[2]
    leading_paired = []
    for i, j in ((0, 1), (0, 2), (2, 1)):
        for r, t in ((0, 1), (0, 2), (2, 1)):
            a = paired_value(i, j, r, t, 0, 0, 0, 0, 0)
            assert a < 0 and paired_value(i, j, t, r, 0, 0, 0, 0, 0) == -a
            assert paired_value(r, t, i, j, 0, 0, 0, 0, 0) == a
            leading_paired.append([i, j, r, t, str(a)])
    # Two mixed-angle tests with a single order and a positive binomial degree.
    c = s.Rational(3, 5)
    a = path_value(1, 0, 1, 1, 0, c, 1, tuple(range(7)))
    b = paired_value(0, 2, 2, 1, 0, 0, 1, c, 1, tuple(range(6)))
    assert a and b
    assert path_value(0, 1, -1, 1, 0, c, 1, tuple(range(7))) == -a
    assert paired_value(2, 0, 1, 2, 0, 0, 1, c, 1, tuple(range(6))) == b
    return dict(
        path_zero=leading_path,
        paired_zero=leading_paired,
        path_next=str(path_value(1, 2, 1, 0, 0, 0, 1)),
        paired_next=str(paired_value(0, 1, 0, 1, 0, 0, 0, 0, 1)),
        mixed_angle_single_order=[str(a), str(b)],
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                simplex=check_simplex(),
                angular_terms=check_dictionary(),
                shells=check_values(),
                bounds=check_bounds(),
            ),
            indent=2,
        )
    )
