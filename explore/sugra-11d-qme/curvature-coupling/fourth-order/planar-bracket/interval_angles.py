"""Fourth order, h=4 and three probes, the two marked parallel layers.

Run with python3 -IB interval_angles.py in the planar bracket directory.
"""

import sys
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from importlib import import_module
from math import comb, lcm, prod
from math import factorial as fac
from pathlib import Path

import flint
import sympy as sp

HERE = Path(__file__).resolve().parent
PLANAR = Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else HERE
sys.path[:0] = [str(HERE), str(PLANAR)]
iv = import_module("interval_four")
master = import_module("interval_master")
static = import_module("interval_static")
gs = list(iv.graphset(4, 3))
ids = (4, 22)


def fr(n):
    return F(int(n.numerator), int(n.denominator))


def div(x, y):
    v, r = divmod(x, y)
    assert not r
    return v


def geo(i, t, shape):
    b, c, l, h, f = t
    u, x, r, m, n = shape
    L = x / u
    R = x / (1 - u)
    layer = x / (u * (1 - u))
    tail = 1 - x - r
    es, pr, aut = gs[ids[i]]
    tt = (
        [L * (1 - m), L * m, R * (1 - n), R * n, b, c, tail, r]
        if i
        else [R * (m - n), R * (1 - m), R * n, b, c, tail, r, L]
    ) + [f, l, h]
    jac = (L * R if i else R * R) * x / (u * (1 - u)) ** 2
    return es, pr, aut, tt, layer, jac


def setup(i, t, shape):
    """T=1. Currents and areas each carry one factor U. Weights carry 6U^2."""
    b, c, l, h, f = t
    u, x, r, m, n = shape
    M = [[1 + b + c, -b, -c], [-b, b + l + f, -f], [-c, -f, c + h + f]]
    a = [
        [
            M[(i + 1) % 3][(j + 1) % 3] * M[(i + 2) % 3][(j + 2) % 3]
            - M[(i + 1) % 3][(j + 2) % 3] * M[(i + 2) % 3][(j + 1) % 3]
            for i in range(3)
        ]
        for j in range(3)
    ]
    U = sum(y * z for y, z in zip(M[0], a[0]))

    def add(x, y):
        return tuple(r + s for r, s in zip(x, y))

    def scale(c, x):
        return tuple(v * c for v in x)

    def sub(x, y):
        return add(x, scale(-1, y))

    def A(x, y):
        return (
            div(iv.area(x, y), U)
            if isinstance(U, flint.fmpz_mpoly)
            else iv.area(x, y) / U
        )

    Y, X, V = [tuple(-j * (r + x * z) - k * h for z in (m, n)) for j, _, k in a]
    Z = sub(X, Y)
    W = sub(V, Y)
    p = (U, 0)
    q = (0, U)
    H = (U, U)
    J = sub(scale(u, add(Y, (U * m, U * n))), scale(i * m, p))
    K = sub(Y, J)
    areas = [
        A(Z, W),
        A(Y, Z),
        A(add(Y, H), W),
        A(Y, J),
        A(add(Y, H), add(J, scale(i, p))),
    ]
    areas += [A(J, p), A(K, q)] if i else [A(K, p), A(add(K, p), q)]
    probes = [sub(X, V), scale(-1, X), add(V, H)]
    weights = []
    for j in [0, 1, 2]:
        x1, x2, x3 = probes[(j + 2) % 3], probes[j], probes[(j + 1) % 3]
        A1, A2, A3 = A(x1, x2), A(x2, x3), A(x3, x1)
        weights.append(2 * A1 * A2 - A3 * (A1 + A2))
    return U, a[0][0], areas, probes, weights


def check(i, t, shape):
    u, _x, _r, m, n = shape
    b, c, _l, _h, f = t
    es, pr, aut, tt, layer, jac = geo(i, t, shape)
    assert aut == i + 1 and pr == (2, 3, 4)
    d = lcm(*(v.denominator for v in tt))
    ts = [int(v * d) for v in tt]
    sig, Z, C0, K, V, g, cov, S, VV, Y = iv.geom(es, pr, ts)
    W = list(iv.stencil(C0, K))
    H = cov + V * g * V.transpose() / 2
    base = sum(v * H[p, q] for (p, q), v in W)
    den = fr(sig * Z * base) / (ts[0] * int(VV) ** 2) * jac * d**10
    U, D, areas, probes, weights = setup(i, t, shape)
    assert F(int(VV), d**4) == layer * U
    assert F(int(S), d**2) == layer * (1 + b + c)
    assert fr(Z) == (-1) ** i * prod(areas) / U**7
    assert [[fr(z) for z in row] for row in Y.tolist()[-3:]] == [
        [v / U for v in p] for p in probes
    ]
    estimate = (
        -prod(areas)
        * areas[1]
        * areas[2]
        / (U**11 * f)
        * (m - n)
        * u
        * (u - i)
        * layer
        * (D / U - 1 / (1 + b + c))
        / 2
    )
    assert estimate == den and den != 0
    assert sum(weights) == 0
    # Compare chamber projections against the ordered-word calculation.
    for j in range(3):
        a1, a2, a3 = probes[(j + 2) % 3], probes[j], probes[(j + 1) % 3]
        for x1, x2, x3 in ((a1, a2, a3), (a3, a2, a1)):
            A, B, H = iv.area(x1, x2) / U, iv.area(x2, x3) / U, iv.area(x3, x1) / U
            assert (
                sum(6 * k * A**r * B**s * H**u for (r, s, u), k in iv.three(0).items())
                == weights[j]
            )

    # full Fourier real numerator at fixed x,y,p, independent w integrated
    # conditional mean: v=A^{-1}(b l0 + c h0), residual expected v²
    C = iv.frame(es, pr)[1]
    assert list(C.tolist())[-2][-3:] == [-1, 0, 1]
    assert list(C.tolist())[-1][-3:] == [0, -1, 1]
    A = 1 + b + c
    for xx, yy in [(2, 1), (1, 3), (-1, 4)]:
        # C rows probe -I at A,B. alpha=A charge -(x-y), beta=B charge x.
        sv = iv.Mat([[-(xx - yy)], [xx]])
        G = V * g * sv
        avg = sum(v * G[p, 0] * G[q, 0] for (p, q), v in W)
        pred = ((b * xx + c * yy) ** 2 / A**2) / ((D / U - 1 / A) / 2)
        assert fr(avg / base) / d == pred


@cache
def moment(i, j, k, l, m, n):
    """Arcsine u moment, triangular x,r moment and ordered or free m,n moment."""
    result = F(comb(2 * j, j), 4**j)
    result *= F(fac(l) * 2 ** (2 + l), prod(17 + 2 * k + 2 * z for z in range(l + 2)))
    if i:
        result *= sum(
            F((-1) ** v * comb(8, v), (1 + m + 8 - v) * (1 + n + v)) for v in range(9)
        )
    else:
        result *= F(fac(n) * fac(8), fac(n + 9) * (10 + m + n))
    return result


def blocks(i):
    ctx = flint.fmpz_mpoly_ctx.get(tuple("bclhfuxrmn"))
    t = ctx.gens()[:5]
    sh = ctx.gens()[5:]
    _b, _c, l, h, f = t
    u, x, _r, m, n = sh
    U, D, areas, _probes, weights = setup(i, t, sh)
    initial = prod(areas[3:]) * u * (u - i)
    terms = defaultdict(F)
    for ex, a in initial.terms():
        terms[tuple(map(int, ex[:5]))] += int(a) * moment(i, *map(int, ex[5:]))
    den = lcm(*(v.denominator for v in terms.values()))
    pol = ctx.from_dict({k + (0,) * 5: int(v * den) for k, v in terms.items() if v})

    assert (
        prod(areas[:3]) * areas[1] * areas[2]
        == -(f**4) * l**3 * h**3 * x**5 * (m - n) ** 5
    )
    assert sum(weights) == 0
    pol *= -(l**3) * h**3 * f**3
    terms = []
    for weight in weights:
        block = pol * div(weight, x**2 * (m - n) ** 2)
        terms.append({indices(ex): F(int(v), den) for ex, v in block.terms()})
    for j, row in enumerate(terms):
        for (a, b0, h0, c0, f0), v in row.items():
            assert terms[-j][h0, c0, a, b0, f0] == v

    def support(z):
        assert all(v == 1 for _, v in z.terms())
        return {tuple(r - 1 for r in indices(e)) for e in z.monoms()}

    return terms, support(U), support(D)


def indices(ex):
    b, c, l, h, f = (1 + int(t) for t in ex[:5])
    assert not any(ex[5:])
    return l, b, h, c, f


def factorials(vals):
    return prod(fac(x - 1) for x in vals)


def convergence(U, D):
    """Every nonempty proper short-edge set, including the exceptional cut T."""
    masks = []
    for key in U:
        flags = (key in D,) + key
        assert sum(flags) == 3
        masks.append(sum(int(v) << j for j, v in enumerate(flags)))
    for J in range(1, 63):
        n = min((J & m).bit_count() for m in masks)
        slots = tuple(j for j in range(6) if J >> j & 1)
        yield slots, 28 * n + int((J & 21) == 21)  # 21 selects T,b,c


def cut(terms, U, D):
    """Scale integration by parts and normalized p^2=1 radial cut."""
    rows = defaultdict(lambda: [F(), F()])
    for j, channel in [(0, 0), (2, 1), (1, 1)]:
        sign = -1 if j == 1 else 1
        for k, v in terms[j].items():
            N = sum(k)
            assert N >= 26
            for d0 in U:
                key = tuple(a + b for a, b in zip(k, d0))
                rows[key][channel] += sign * F(2 * N - 79 + 27 * (d0 in D), 4) * v
    tests = list(convergence(U, D))
    out = {}
    for k, (x, y) in rows.items():
        if not (x or y):
            continue
        # gamma(a)/gamma(29/2) with a=85/2-N
        N = sum(k)
        alpha = (85 - 2 * N,) + tuple(2 * r for r in k)
        assert all(sum(alpha[j] for j in slots) > bound for slots, bound in tests)
        assert 29 <= N <= 33
        ratio = F(factorials(k), 1)
        for m in range(1, N - 28 + 1):
            ratio /= F(29, 2) - m
        assert ratio == factorials(k) * half(42 - N) / half(14)
        out[k] = x * ratio, y * ratio
    return out


@cache
def half(n):
    return (
        F(fac(2 * n), 4**n * fac(n))
        if n >= 0
        else F((-4) ** (-n) * fac(-n), fac(-2 * n))
    )


d = 27
m = 13


@cache
def bubble(h, f):
    return (
        half(h + f - m - 1)
        * half(m - h)
        * half(m - f)
        / fac(h - 1)
        / fac(f - 1)
        / fac(d - h - f - 1)
    )


@cache
def one(h, f):
    if not f:
        return 0
    if not h:
        return bubble(1, 1) * F(
            (-1) ** (f + 1) * (d - 2) * fac(d - 3),
            2 * (m - f) * fac(f - 1) * fac(d - f - 2),
        )
    if f > 1:
        return one(h - 1, f) - F(d - 2 * h - f, f - 1) * one(h, f - 1)
    if h > 1:
        return (-(d - 2 - h) * one(h - 1, 1) + (d - 2) * bubble(h, 1)) / (h - 1)
    return -(d - 2) * bubble(1, 1) * sum(F(1, i) for i in range(1, d - 3))


@cache
def contact(h, f):
    return (
        half(m)
        * fac(h + f - m - 1)
        * fac(m - h - 1)
        * fac(m - f - 1)
        / fac(m - 1)
        / fac(h - 1)
        / fac(f - 1)
        / fac(2 * m - h - f - 1)
    )


def boundary(terms):
    """The scale endpoint T=infinity, after merging b,l and c,h."""
    value = F()
    count = 0
    for j, row in enumerate(terms):
        for k, v in row.items():
            if sum(k) != 26:
                continue
            l, b, h, c, f = k
            left, right = l + b, h + c
            assert (
                max(left, right, f) < 13 and min(left + f, right + f, left + right) > 13
            )
            values = one(right, f), one(f, left), one(f, right)
            assert one(right, f) == one(left, f)
            assert sum(values) == contact(right, f)
            value += v * values[j] * factorials(k) / half(13)
            count += 1
    return count, value


def coordinates(v):
    """Return coefficients in 1, pi^2, pi^2 log 2 - 7 zeta(3)/6."""
    P, T, L = master.P, master.T, master.L
    v = sp.expand(v)
    a = v.subs({P: 0, T: 0, L: 0})
    b = v.coeff(P).subs(L, 0)
    c = v.coeff(P).coeff(L)
    assert sp.expand(a + b * P + c * (P * L - 7 * T / 6) - v) == 0
    return str(a), str(b), str(c)


def check_poles():
    """Collect coefficients of both singular powers before the final contraction."""
    basis = master.constants()
    signs = []
    for a in (0, 1):
        for mon in (1, master.P, master.L * master.P):
            rows = []
            for b in range(a + 1):
                v = []
                for channel in basis:
                    pol = sp.Poly(channel[a - b], master.P, master.L, master.T)
                    c = pol.coeff_monomial(mon)
                    assert (
                        sum(
                            pol.coeff_monomial(t) * t
                            for t in (1, master.P, master.L * master.P)
                        )
                        == pol.as_expr()
                    )
                    if c:
                        v.append((len(v), c))
                    else:
                        v.append(None)
                rows.append([(i, flint.fmpq(str(x[1]))) for i, x in enumerate(v) if x])
            signs.append(rows)

    def verify(row):
        for a in signs:
            assert not sum(
                co * row[j][i] for i, values in enumerate(a) for j, co in values
            )
        assert not row[5][0] and not row[5][1]

    return verify


def main():
    for i in range(2):
        for ts in ([2, 3, 5, 7, 11], [7, 11, 23, 13, 5]):
            for vals in (
                (2, 5, 3, 7, 1, 5, 4, 5, 1, 3),
                (3, 7, 2, 9, 1, 5, 7, 8, 3, 5),
            ):
                shape = [F(a, b) for a, b in zip(vals[::2], vals[1::2])]
                check(i, [F(t, 3) for t in ts], shape)
    print("8 geometries, 48 chamber weights, 24 independent Fourier coefficients")
    maps = []
    result = []
    for i in range(2):
        terms, U, D = blocks(i)
        count, face = boundary(terms)
        maps.append(cut(terms, U, D))
        result.append(sp.Rational(face))
        print(
            "graph",
            ids[i],
            "boundary terms",
            count,
            "shift",
            face * 1536**2 / (48 * (1 + i)),
            "kites",
            len(maps[i]),
            flush=True,
        )
    keys = sorted(
        set(maps[0]) | set(maps[1]), key=lambda x: (sum(x), x[-1], x[0] + x[1])
    )
    verify = check_poles()
    for j in (0, 1):
        count = 0
        total = [[static.NIL] * 7 for i in (0, 1)]
        for key in keys:
            weights = [flint.fmpq(str(p.get(key, (F(), F()))[j])) for p in maps]
            if not any(weights):
                continue
            row = static.static(*key, j, 3)
            assert row == static.alternate(*key, j)
            verify(row)
            count += 1
            for A, w in zip(total, weights):
                for ix, u in enumerate(row):
                    A[ix] += w * u
        print("channel", j, "reflected reductions and pole tests", count)
        for i, entry in enumerate(total):
            value = master.finite(entry)
            print(
                "graph",
                ids[i],
                "channel",
                j,
                *coordinates(value * 1536**2 / (48 * (1 + i))),
            )
            result[i] += value
        static.static.cache_clear()
        static.block.cache_clear()
    shifts = [v * 1536**2 / (48 * (1 + i)) for i, v in enumerate(result)]
    print("s^6 V^2 coordinates in 1, pi^2, pi^2 log 2 - 7 zeta(3)/6")
    for i, v in enumerate(shifts):
        print("graph", ids[i], *coordinates(v))
    print("total", *coordinates(sum(shifts)))


if __name__ == "__main__":
    main()
