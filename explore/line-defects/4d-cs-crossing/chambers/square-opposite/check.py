"""Exact four-word data for the square whose paired spokes are opposite."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from math import comb, prod
from pathlib import Path
import json, sys
import sympy as s
from flint import fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import resistance


def square():
    key, X, H, Y, (b, d), rows = list(resistance.cores())[4]
    assert key == ((0, 2), (0, 3), (1, 4), (1, 5), (2, 4), (2, 5), (3, 4), (3, 5))
    assert b is None and d[1] == 7
    P = d[0]
    assert P.content() == 192
    terms = sorted((tuple(map(int, m)), int(c) // 192) for m, c in P.terms())
    assert len(terms) == 823
    # Check both separate swaps on the signed numerator.
    A, B, c, d, E, F, G, H1 = X.context().gens()
    for order in ((B, A, c, d, G, H1, E, F), (A, B, d, c, F, E, H1, G)):
        assert P.compose(*order) == P
    R = A * (E + F) + E * F
    S = B * (G + H1) + G * H1
    J = (E + F) * S + (G + H1) * R
    delta = (A + B) * (E + F + G + H1) + (E + G) * (F + H1)

    def clear(poly):
        t = 0
        for (a, b, k, l, e, f, g, h), v in poly.terms():
            assert a + e + f <= 2 and b + g + h <= 2
            t += (
                v
                * A**a
                * B**b
                * c**k
                * d**l
                * E**e
                * F**f
                * G**g
                * H1**h
                * R ** (2 - a - e - f)
                * S ** (2 - b - g - h)
            )
        return t / (R * S)

    assert clear(X) == J
    assert clear(H) == delta
    assert clear(Y) == 1 + c * (A + B + F + H1) + d * (A + B + E + G) + c * d * delta
    return terms


def simple(l, n):
    """Partial fractions of z^l/(1+z)^n. Tags 0 and 1 mean poles at 0 and -1."""
    assert n > l
    if l >= 0:
        for j in range(l + 1):
            yield 1, n - j, (-1) ** (l - j) * comb(l, j)
    else:
        h = -l
        for j in range(1, h + 1):
            yield 0, j, (-1) ** (h - j) * comb(n + h - j - 1, h - j)
        for j in range(1, n + 1):
            yield 1, j, (-1) ** h * comb(h + n - j - 1, n - j)


@cache
def moment(i, j, D, k):
    """Return the rational and arctan(1/D) coefficients of the c,d moment."""

    def radial(n):
        x, y = 0, 1
        for u in range(2, n + 1):
            x = ((2 * u - 3) * x - D / (1 + D**2) ** (u - 1)) / (2 * u - 2)
            y = Q(2 * u - 3, 2 * u - 2) * y
        return x, y

    out = [0, 0]
    for m in range(i + 1):
        l = m + j - 2
        for tag, n, num in simple(l, j + 1):
            co = comb(i, m) * (-1) ** (i - m) * D ** (-2 * l - 1) * num
            if tag:
                for t, v in enumerate(radial(n)):
                    out[t] += v * co
            else:
                out[0] += co * D ** (1 - 2 * n) / (2 * n - 1)
    beta = (Q(2, 5), Q(4, 15), Q(16, 15))[j]
    return tuple(2 * beta * ((1 + D**2) / k) ** (j - i) * a for a in out)


def power_series(base, slope, exponent, n):
    """Coefficient of degree n in an integral power of an affine function."""
    if exponent >= 0:
        if n > exponent:
            return 0
        m = comb(exponent, n)
    else:
        m = (-1) ** n * comb(n - exponent - 1, n)
    return m * base ** (exponent - n) * slope**n


def series(factors, n):
    out = [1] + [0] * n
    for b, a, p in factors:
        arr = [power_series(b, a, p, j) for j in range(n + 1)]
        out = [sum(out[k] * arr[j - k] for k in range(j + 1)) for j in range(n + 1)]
    return out


@cache
def split(i, j, m, n, M, N, R0, S0):
    """Polynomial integral and the integrated R pole (without its log)."""
    J = M * S0 + N * (M + R0)
    top = i + j - m - n
    poly = 0
    if top >= 0:
        coeffs = series([(-1, 1, j), (M, R0, -m), (-N, N + S0, -n)], top)
        poly = sum(x / (top - k + 1) for k, x in enumerate(coeffs))
    simple = rest = 0
    if m > 0:
        # R=M A+R0, S=(J-N R)/M.
        coeffs = series([(-R0, 1, i), (M + R0, -1, j), (J, -N, -n)], m - 1)
        for l in range(1, m + 1):
            coef = coeffs[m - l] * M ** (n - i - j - 1)
            if l == 1:
                simple = coef
            else:
                rest += coef * (R0 ** (1 - l) - (R0 + M) ** (1 - l)) / (l - 1)
    return poly, rest, simple


def kernel(terms, D, u, v, y):
    """Exact four coefficient functions after folding and integration of three edges."""
    D, u, v, y = map(Q, (D, u, v, y))
    assert D > 0 and all(0 < t < 1 for t in (u, v, y))
    k = 1 + D**2 * (1 - u)
    Z = k - 1
    W = D**2 * u / k
    E = Z * y
    F = W * y * v
    G = Z - E
    H = W - F
    M = E + F
    N = G + H
    J = M * (N + G * H) + N * E * F
    out = [Q(0)] * 4
    for (a, b, i, j, e, f, g, h), n in terms:
        pol, rest, log = split(a, b, a + e + f - 2, b + g + h - 2, M, N, E * F, G * H)
        vals = moment(i, j, D, k)
        scale = n * E**e * F**f * G**g * H**h
        for b0, v0 in enumerate(vals):
            out[2 * b0] += scale * v0 * (pol + 2 * rest)
            out[2 * b0 + 1] += scale * v0 * 2 * log
    return [x * D**2 * Z * W * y / (3072 * k * J) for x in out]


def residues(terms):
    D, k, z = s.symbols("D k z")
    t = s.symbols("t")
    cases = sorted(
        set(
            (a, b, a + e + f - 2, b + g + h - 2)
            for (a, b, i, j, e, f, g, h), n in terms
        )
    )
    for i, j in set((m[2], m[3]) for m, n in terms):
        for l in range(j - 2, i + j - 1):
            assert (
                s.cancel(
                    z**l / (1 + z) ** (j + 1)
                    - sum(co / (z + tag) ** n for tag, n, co in simple(l, j + 1))
                )
                == 0
            )
        a, b = moment(i, j, D, k)
        # Differentiate the radial moments in the lower endpoint with fixed external D.
        for l in range(j - 2, i + j - 1):
            T = 0
            for tag, n, co in simple(l, j + 1):
                if tag:
                    u = s.atan(1 / D)
                    for r in range(2, n + 1):
                        u = ((2 * r - 3) * u - D / (1 + D**2) ** (r - 1)) / (2 * r - 2)
                else:
                    u = D ** (1 - 2 * n) / (2 * n - 1)
                T += co * u
            assert s.cancel(s.diff(T, D) + D ** (2 * l) / (1 + D**2) ** (j + 1)) == 0
    for a, b, m, n in cases:
        for M, N, R0, S0 in ((3, 7, 1, 2), (5, 4, 2, 3)):
            M, N, R0, S0 = map(Q, (M, N, R0, S0))
            poly, r, l = split(a, b, m, n, M, N, R0, S0)
            other, s0, l0 = split(b, a, n, m, N, M, S0, R0)
            assert poly == other
            z0 = t**a * (1 - t) ** b / (M * t + R0) ** m / (N * (1 - t) + S0) ** n
            ant = s.integrate(s.apart(z0, t), t, risch=True)
            # Use definite primitive values after collecting real logarithms.
            expected = (
                poly + r + s0 + l * s.log((M + R0) / R0) + l0 * s.log((N + S0) / S0)
            )

            def logabs(expr):
                return expr.replace(s.log, lambda y: s.log(abs(y)))

            diff = s.expand_log(
                logabs(ant.subs(t, 1) - ant.subs(t, 0)) - expected, force=True
            )
            assert s.simplify(diff) == 0, (a, b, m, n, diff)
    return len(cases)


def closure():
    E, L, k, D = s.symbols("E L k D")
    Q0 = 1 + D**2
    Z = k - 1
    W = Q0 / k - 1
    r = L / k
    M = (1 + r) * E
    N = Z + W - M
    J = M * N + N * r * E**2 + M * (Z - E) * (W - r * E)
    J0 = (1 + r) * D**2 - ((1 + W) + 2 * r + (1 + Z) * r**2) * E
    assert not s.cancel(J - E * J0)
    B = (Q0 - k) / (k - 1)
    linear = [s.S.Zero, B, -k, -1, -Q0, -1 + s.I * D, -1 - s.I * D]
    second = [s.S.Zero, 1, Q0, 1 + s.I * D, 1 - s.I * D]
    third = [s.S.Zero, s.I, -s.I]

    def pairwise(row):
        return [x - y for i, x in enumerate(row) for y in row[i + 1 :]]

    def strip(z, var, roots):
        num, den = s.cancel(z).as_numer_denom()
        rest = 1
        for item in [num, den]:
            if not item:
                continue
            p = s.Poly(item, var)
            coeff = p.LC()
            rem = s.cancel(p.as_expr() / coeff)
            for a0 in roots:
                while not s.cancel(rem.subs(var, a0)):
                    rem = s.cancel(rem / (var - a0))
            assert rem == 1, (z, rem)
            rest *= coeff
        return rest

    count = 0
    for extra in [N, 1 + r + r * E]:
        factors = [E, Z - E, J0, extra]
        slopes = [s.diff(x, E) for x in factors]
        roots = [s.cancel(-a0.subs(E, 0) / b) for a0, b in zip(factors, slopes)]
        for t in slopes + pairwise(roots) + [r, 1 + r, B, Z, W]:
            c = strip(t, L, linear)
            h = strip(c, k, second)
            strip(h, D, third)
            count += 1
        # At L=0 only 0, 1+W/Z and 1+W/(Z(1+W)) remain on the E/Z path.
        endpoint = 1 + W / Z if extra == N else None
        check = s.cancel((roots[2] / Z).subs(L, 0) - 1 - W / (Z * (1 + W)))
        assert check == 0
        if endpoint is not None:
            assert not s.cancel((roots[3] / Z).subs(L, 0) - endpoint)
    for t in pairwise(linear) + [B, Z + W, Z, W]:
        h = strip(t, k, second)
        strip(h, D, third)
        count += 1
    for t in pairwise(second):
        strip(t, D, third)
        count += 1
    return count


def check():
    terms = square()
    cases = residues(terms)
    count = closure()
    tests = []
    for point in [
        (1, "1/2", "1/3", "2/3"),
        ("2/3", "1/3", "1/2", "1/2"),
        (2, "1/2", "2/3", "1/4"),
    ]:
        tests.append(dict(point=point, kernel=list(map(str, kernel(terms, *point)))))
    raw = json.dumps(terms, separators=(",", ":")).encode()
    return dict(
        terms=len(terms),
        sha256=sha256(raw).hexdigest(),
        original=sha256(
            json.dumps([(m, c * 192) for m, c in terms], separators=(",", ":")).encode()
        ).hexdigest(),
        residue_cases=cases,
        letter_checks=count,
        examples=tests,
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
