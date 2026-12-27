"""Harmonic zeros of the reduced cubic. Signed theta phases and rigorous intervals."""

import sys
from fractions import Fraction as F
from functools import cache
from itertools import combinations_with_replacement, permutations, product
from math import ceil, comb, factorial, floor, prod
from pathlib import Path

import sympy as sp
from flint import fmpq as Q

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))

import reduced

a, b, u, v, h, z = G = reduced.RING.gens()
c = 1 - a - b
one = reduced.RING.constant(1)
zero = one - 1
plan = [
    (h * (1 - v), h, zero),
    (zero, h, zero),
    (h * v + z, h + z, v),
    (h + z, z, v),
    (h * (1 - v) + z, h + z, v),
    (h * (1 - v), zero, zero),
    (h, zero, zero),
    (zero, zero, zero),
    (h + z, h + z, v),
    (h, h, zero),
]
nonp = [
    (u * (1 - v), z * (1 - u), v * (1 - z)),
    (1 - u, 1 - v, 1 - z),
    (u * (1 - v), u * (1 - z), v * (1 - z)),
    (1 - u, 1 - u, 1 - v),
]


def geom(x):
    return a * x[0] + b * x[1] + c * x[2]


def maps(non):
    if not non:
        yield G
        yield a, b, u, 1 - v, h, 1 - h - z
        return
    for inv in (0, 1):
        for i, j, k in permutations((u, v, z) if not inv else (1 - u, 1 - v, 1 - z)):
            for p, q, t in permutations((a, b, c)):
                yield p, q, i, j, h, k


def integrate12(x, idx, lo, hi):
    den, F = x.integral(idx)
    assert 12 % den == 0
    return (12 // den) * (
        F.compose(*G[:idx], hi, *G[idx + 1 :]) - F.compose(*G[:idx], lo, *G[idx + 1 :])
    )


def theta_rows():
    """Integrate each soft tail before matching the 128 signed phases."""
    out = [[0, zero, zero] for _ in range(14)]
    for shape in reduced.SHAPES:
        for slot in range(4):
            non = shape[0] == 2 and slot >= 2
            basis, zeroth, first = reduced.derivatives(shape, slot)
            t = slot + 2
            lo, hi = zero, one
            if shape[0] == 1 or slot >= 2:
                if slot % 2:
                    hi = G[t - 1]
                else:
                    lo = G[t + 1]
            if shape[0] == 1:
                if slot < 2:
                    M = a, b, v, v, z + h, z
                else:
                    M = a, c, z + h, z, v, v
                weight = a * a
            elif not non:
                if slot == 0:
                    M = a, b, v, v, z + h, z
                else:
                    M = b, a, v, v, z + h, z
                weight = -a * b
            else:
                M = a, b, u, v, z, z
                weight = -a * b
            assert all(x.derivative(t) == 0 for x in basis)
            basis = [x.compose(*M) for x in basis]
            zeroth = weight * integrate12(zeroth, t, lo, hi).compose(*M)
            first = [weight * integrate12(x, t, lo, hi).compose(*M) for x in first]
            targets = [1 - 2 * geom(x) for x in (nonp if non else plan)]
            for s0 in product((1, -1), repeat=4):
                s = (1, *s0)
                phi = sum(q * x for q, x in zip(s, basis))
                val = prod(s) * zeroth
                der = prod(s) * sum(q * x for q, x in zip(s, first))
                for M1 in maps(non):
                    p = phi.compose(*M1)
                    if p in targets:
                        sg = 1
                    elif -p in targets:
                        sg = -1
                    else:
                        continue
                    j = targets.index(sg * p) + (10 if non else 0)
                    break
                else:
                    raise RuntimeError((shape, slot, s0, phi))
                out[j][0] += 1
                out[j][1] += sg * val.compose(*M1)
                out[j][2] += der.compose(*M1)
    for j, (m, q, d) in enumerate(out):
        y = geom((plan + nonp)[j])
        changes = [M for M in maps(j >= 10) if y.compose(*M) == y]
        assert sum(q.compose(*M) for M in changes) == 0
        assert d % 12 == 0
        out[j] = m, d // 12
    assert sum(m for m, d in out) == 128
    return out


# Lowercase scalar tails, uppercase complements. h,z,p are barycentrics for planar triangle.
T = [
    "hV",
    "h",
    "0",
    "hv z",
    "h z",
    "z",
    "v",
    "uV",
    "zU",
    "vZ",
    "U",
    "V",
    "Z",
    "uZ",
    "hV z",
]
Tc = [
    "z p hv",
    "z p",
    "1",
    "p hV",
    "p",
    "p h",
    "V",
    "U uv",
    "Z zu",
    "V vz",
    "u",
    "v",
    "z",
    "U uz",
    "p hv",
]
X = [
    (0, 1, 2),
    (2, 1, 2),
    (3, 4, 6),
    (4, 5, 6),
    (14, 4, 6),
    (0, 2, 2),
    (1, 2, 2),
    (2, 2, 2),
    (4, 4, 6),
    (1, 1, 2),
    (7, 8, 9),
    (10, 11, 12),
    (7, 13, 9),
    (10, 10, 11),
]


def terms(idx, opp):
    return [
        a + (s if s != "1" else "")
        for a, n in zip("abc", X[idx])
        for s in (Tc if opp else T)[n].split()
        if s != "0"
    ]


@cache
def sufficient(rows, budget):
    options = [p for p in combinations_with_replacement(rows, 4)]
    return any(
        all(sum(c[l] for c in p) <= budget[l] for l in range(len(budget)))
        for p in options
    )


def faces(idx, d):
    """Absolute moments near both ends after removing the six explicit cases."""
    tests = 0
    non = idx >= 10
    groups = ["abc", "uU", "vV", "zZ"] if non else ["abc", "vV", "hzp"]
    values = [(a, b), (u,), (v,), (z,)] if non else [(a, b), (v,), (h, z)]
    for pivot in product(*groups):
        m = {}
        for group, x, q in zip(groups, values, pivot):
            m.update(dict(zip([t for t in group if t != q], x)))
            m[q] = 1 - sum(x)
        M = (m["a"], m["b"], m["u"] if non else u, m["v"], h if non else m["h"], m["z"])
        W = d.compose(*M)

        for opp in (0, 1):
            if (idx, opp) in {(0, 0), (1, 0), (5, 0), (6, 0), (9, 0), (8, 1)}:
                continue
            words = terms(idx, opp)
            assert sum(prod(m[x] for x in p) for p in words) == (
                1 - geom((plan + nonp)[idx]) if opp else geom((plan + nonp)[idx])
            ).compose(*M)
            if any(all(x in pivot for x in p) for p in words):
                continue
            names = [next(q for q in m if m[q] == x) for xs in values for x in xs]
            rows = tuple(sorted({tuple(w.count(n) for n in names) for w in words}))
            for (ai, bi, ui, vi, hi, zi), coef in W.terms():
                deg = (ai, bi, ui, vi, zi) if non else (ai, bi, vi, hi, zi)
                budget = tuple(2 * k + (1 if t < 2 else 2) for t, k in enumerate(deg))
                assert sufficient(rows, budget), (
                    idx,
                    opp,
                    pivot,
                    words,
                    names,
                    deg,
                    coef,
                )
                tests += 1
    return tests


@cache
def odd(i):
    return prod(range(1, 2 * i, 2))


@cache
def flat(i, j):
    return Q(factorial(i) * factorial(j), factorial(1 + i + j))


@cache
def tri(i, j):
    return Q(factorial(i) * factorial(j), factorial(2 + i + j))


@cache
def arc(i, j):
    return Q(odd(i) * odd(j), factorial(i + j) * 2 ** (i + j))


@cache
def pair(i, k):
    return Q(2**i * factorial(i) * odd(k), odd(i + k + 1))


@cache
def ang(i, j, k):
    return Q(odd(i) * odd(j) * odd(k), odd(i + j + k + 1))


@cache
def mix(mode, i, j, f, l):
    if mode == 0:
        return sum(
            (-1) ** t * comb(f, t) * arc(i + t, j) * flat(l + t, 0)
            for t in range(f + 1)
        )
    if mode == 1:
        return arc(i, j + f) * flat(l, 0)
    if mode == 2:
        return sum(
            (-1) ** t * comb(f, t) * arc(i + t, j) * flat(l, t) for t in range(f + 1)
        )
    if mode == 3:
        return arc(i + f, j) * flat(l, 0)
    if mode == 4:
        return arc(i + f, j) * flat(l, f)
    if mode == 5:
        return arc(i, j) * flat(l, 0)
    raise RuntimeError


def planar(jj, d, N):
    # condition on S=a+b,Q=a/S, then Y=S(z+h f(Q,v))+(1−S)v or S h f(Q,v)
    mode = (0, 1, 2, 3, 0, 4, 3, 5, 5, 5)[jj]
    core = jj in (2, 3, 4, 8)
    rows = [Q(0) for _ in range(N + 1)]
    for (i, j, _, v, r, z), w in d.terms():
        assert _ == 0
        for n in range(1 if jj == 7 else N + 1):
            for f in range(n + 1) if core else (n,):
                for p in range(n - f + 1) if core else (0,):
                    k = n - f - p
                    q = comb(n, f) * comb(n - f, p) * int(w)
                    rows[n] += (
                        q
                        * pair(i + j + f + p, k)
                        * tri(r + f, z + p)
                        * mix(mode, i, j, f, v + k)
                    )
    return rows


def nonplanar(jj, d, N):
    rows = [Q(0) for _ in range(N + 1)]
    for (a, b, u, v, h, z), w in d.terms():
        assert h == 0
        for n in range(N + 1):
            for i in range(n + 1):
                for j in range(n - i + 1):
                    k = n - i - j
                    if jj == 10:
                        t = flat(u + i, j) * flat(v + k, i) * flat(z + j, k)
                    elif jj == 11:
                        t = flat(u, i) * flat(v, j) * flat(z, k)
                    elif jj == 12:
                        t = flat(u + i + j, 0) * flat(v + k, i) * flat(z, j + k)
                    elif jj == 13:
                        t = flat(u, i + j) * flat(v, k) * flat(z, 0)
                    q = comb(n, i) * comb(n - i, j) * int(w)
                    rows[n] += q * ang(a + i, b + j, k) * t
    return rows


def endpoints(rows):
    A, B, V, H, Z = sp.symbols("a b v h z")
    half = sp.Rational(1, 2)

    def average(p):
        return sp.expand(
            sum(w * sp.rf(half, i) / factorial(i) for (i,), w in sp.Poly(p, A).terms())
        )

    def value(p):
        return sp.sympify(str(p)).subs("w", H)

    def simplex(p):
        return sum(
            w * sp.rf(half, i) * sp.rf(half, j) / sp.rf(3 * half, i + j)
            for (i, j), w in sp.Poly(p, A, B).terms()
        )

    constants = []
    for idx, factor in zip(
        (0, 1, 5, 6, 9),
        (A**2 * (A * (1 - V) + B), A**2 * B, A**2 * (1 - V), A**2, A**2 * (A + B)),
        strict=True,
    ):
        S = sp.cancel(value(geom(plan[idx])) / H)
        G = sp.integrate(value(rows[idx][1]) / 4, (Z, 0, 1 - H))
        assert G.subs(H, 1).expand() == 0
        assert sp.cancel(G / factor).is_polynomial()
        constants.append(simplex(sp.integrate(sp.cancel(G.subs(H, 0) / S), (V, 0, 1))))
        if idx == 1:
            P = average(sp.integrate(sp.cancel(G / B).subs(B, 0), (V, 0, 1)))
            assert 16 * P == 7 - 2 * H + 15 * H**2 - 20 * H**3
            left = sum(w / (2 * i - 1) for (i,), w in sp.Poly(P, H).terms())
    assert sum(constants) == -sp.Rational(7, 5)
    # Fold the exceptional y=1 endpoint, replacing v by 1-v.
    weight = value(rows[8][1]) / 4
    assert sp.cancel(weight / A**2).is_polynomial()
    G = average(sp.integrate(weight.subs({B: 1 - A, V: 1 - V, Z: 1 - H}), (H, 0, 1)))
    assert 8 * G == 30 * V**2 - 33 * V + 1
    right = sp.integrate(G / sp.sqrt(V), (V, 0, 1))
    assert (left, right) == (-half, -1)
    print("constant pieces", *constants, "sum", sum(constants))
    print("square root pieces", left, right, "sum", left + right)
    print(
        "relative shift, limit",
        sp.Rational(1, 40) - sum(constants) / 4,
        "inverse root",
        -(left + right) / 8,
    )


def shifts(values, bound):
    def atan(x, n):
        return sum(F((-1) ** i, (2 * i + 1) * x ** (2 * i + 1)) for i in range(n))

    lo, hi = (16 * atan(5, m) - 4 * atan(239, n) for m, n in [(42, 15), (43, 16)])
    assert 3 < lo < hi < F(22, 7)
    pi0 = F(floor(lo * 10**60), 10**60)
    pi1 = F(ceil(hi * 10**60), 10**60)
    for n, places in enumerate((22, 22, 22, 22, 18, 12, 7, 4), start=1):
        lower = upper = F(0)
        for k, ak in enumerate(values, 1):
            t = (-1) ** (k + n + 1) * ak / factorial(2 * k + 1)
            lower += t * (n * (pi0 if t >= 0 else pi1)) ** (2 * k)
            upper += t * (n * (pi1 if t >= 0 else pi0)) ** (2 * k)
        k = len(values) + 1
        z = F(22 * n, 7)
        ratio = F((k + 1) ** 2, k * k) * z * z / ((2 * k + 2) * (2 * k + 3))
        assert ratio < 1
        rem = bound * k * k * z ** (2 * k) / factorial(2 * k + 1) / (1 - ratio)
        low, high = floor((lower - rem) * 10**places), ceil((upper + rem) * 10**places)
        print("root", n, "10^" + str(places), "times relative shift", low, high)
        if n == 1:
            assert (low, high) == (-117932659290680696135, -117932659290680696134)
        if n == 2:
            assert (low, high) == (1194294100127130553607, 1194294100127130553608)
        assert high < 0 if n == 1 else low > 0


def run():
    rows = theta_rows()
    endpoints(rows)
    top = 41
    moments = [Q(0) for _ in range(2 * top - 1)]
    bound = F(0)
    for j, (count, d) in enumerate(rows):
        tests = faces(j, d) if j != 7 else 0
        # The polynomial d uses four times the density for these coordinates.
        res = (planar if j < 10 else nonplanar)(j, d, len(moments) - 1)
        moments = [a + b / 4 for a, b in zip(moments, res, strict=True)]
        bound += F(sum(abs(int(c)) for i, c in d.terms()), (8 if j < 10 else 4))
        if j == 7:
            assert res[0] == Q(2, 5) and not any(res[1:])
        print(
            "phase",
            j,
            "entries",
            count,
            "face tests",
            tests,
            "mass",
            res[0] / 4,
            flush=True,
        )
    assert not moments[0]
    print("absolute mass bound", bound)
    old = {
        int(s.split()[0]): F(s.split()[-1])
        for s in (here / "reduced.log").read_text().split("d^(k-3) V\n")[1].splitlines()
        if s
    }
    prev = Q(0)
    vals = []
    for k in range(1, top + 1):
        j = 2 * k - 2
        v = sum((-2) ** i * comb(j, i) * moments[i] for i in range(j + 1))
        prev += v * (j + 1)
        coeff = F(str(prev))
        if k <= 9:
            assert coeff == -9 * factorial(2 * k + 1) * old.get(k, 0) / 6**k
        vals.append(coeff)
        print("a", k, coeff)
    shifts(vals, bound)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    run()
