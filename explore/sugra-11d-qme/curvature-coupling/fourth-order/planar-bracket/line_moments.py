"""The symmetric M2 moment from two Yangian triangles, at every mode degree."""

from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import factorial
from pathlib import Path

import sympy as sp
from flint import fmpz_mpoly_ctx

here = Path(__file__).resolve().parent
ring = fmpz_mpoly_ctx.get(("u", "h", "i"))
u, h, i = ring.gens()
phases = (
    (u, 1 - u - h, h * i, h * (1 - i)),
    (u * i, h * i, h * (1 - i), 1 - u - h + u * (1 - i)),
    (u * i, h * i, (1 - h) * (1 - i), h * (1 - i) - (1 - u - h) * i),
)
wa = i * (1 - i) * (1 - 3 * (u + 2 * h) + 3 * (u + 2 * h) ** 2)
wb = i**2 * (1 - i)


@cache
def simplex(a, b, c):
    return Q(factorial(a) * factorial(b), factorial(a + b + 2) * (c + 1))


def integral(p):
    return sum(int(x) * simplex(*map(int, j)) for j, x in p.terms())


def moment(k, args, weight):
    s = ring.constant(0)
    for b, c, d in product((-1, 1), repeat=3):
        p = args[0] + b * args[1] + c * args[2] + d * args[3]
        s += b * c * d * p ** (2 * k - 2)
    return integral(weight * s)


def generating():
    """Simplex first, then the affine coordinate w=2i-1."""
    w, z, t, H, m, h0, j = sp.symbols("w z t H m h0 j")
    r = (1 + w) / 2

    def pole(x):
        return 1 / (1 - z * x)

    a = bc = 0
    for b, c, d in product((-1, 1), repeat=3):
        s = b * c * d
        x, y, f = map(pole, (1, b, c * r + d * (1 - r)))
        a += (
            s
            * x
            * y
            * f
            * (2 * x**2 + 2 * y**2 + 14 * f**2 - x * y + 5 * x * f - 4 * y * f)
        )
        bc += s * (
            pole(r + d * (1 - r)) * pole(b * r + c * (1 - r)) * pole(d)
            + pole(r + c * (1 - r))
            * pole(b * r + d * (1 - r))
            * pole(c * (1 - r) - d * r)
        )

    def integrate(p):
        p = sp.factor(p)
        p = sp.factor((p + p.subs(z, -z)) / 2)
        parts = sp.Add.make_args(sp.apart(p, w))
        answer = 0
        for part in parts:
            num, den = part.as_numer_denom()
            n = sp.degree(den, w)
            if not n:
                answer += sp.integrate(num, (w, -1, 1)) / den
                continue
            assert not num.has(w)
            assert any(
                sp.cancel(part * (1 + s * w * z) ** n).has(w) is False for s in (-1, 1)
            )
            average = (0, H, 1 / (1 - z**2), 1 / (1 - z**2) ** 2)[n]
            answer += 2 * part.subs(w, 0) * average
        return sp.cancel(sp.cancel(answer).subs(z**2, t))

    ia = integrate(a * r * (1 - r) / 2)
    ib = integrate(bc * r**2 * (1 - r) / 2)
    x = 1 / (1 - t)
    assert (
        sp.cancel(ia - (48 * x**5 - 92 * x**4 + 26 * x**3 + H * (8 * x**3 + 10 * x**2)))
        == 0
    )
    assert (
        sp.cancel(
            ib - (x**3 / 3 - 11 * x**2 / 12 - 5 * x / 8 + H * x + 5 * (H - 1) / (8 * t))
        )
        == 0
    )

    def power(n, k):
        return sp.prod((k + l) / l for l in range(1, n))

    def harmonic(n):
        f = sp.expand(power(n, m - j))
        rem = f.subs(j, -sp.Rational(1, 2))
        return rem * h0 + sp.summation(sp.cancel((f - rem) / (2 * j + 1)), (j, 0, m))

    ca = (
        48 * power(5, m)
        - 92 * power(4, m)
        + 26 * power(3, m)
        + 8 * harmonic(3)
        + 10 * harmonic(2)
    )
    cb = (
        power(3, m) / 3
        - 11 * power(2, m) / 12
        - sp.Rational(5, 8)
        + h0
        + 5 / (8 * (2 * m + 3))
    )
    value = (7 * cb - ca / ((2 * m + 3) * (2 * m + 4))) / (3 * (2 * m + 2))
    assert (
        sp.cancel(
            value
            - m / 9
            + sp.Rational(1, 2)
            - h0 / (2 * m + 2)
            - (h0 - 1) / (2 * m + 4)
        )
        == 0
    )
    print("rational generating functions", 2, "increment identity", True)

    # Differentiate the two antiderivatives used for summing odd reciprocals.
    g = sp.atanh(z)
    assert sp.simplify(sp.diff(g * g, z) - 2 * g / (1 - z * z)) == 0
    assert (
        sp.simplify(
            sp.diff(g * g - 2 * z * g + z * z, z)
            - 2 * z * (z * g - z * z) / (1 - z * z)
        )
        == 0
    )
    print("generating series antiderivatives", 2)


def main():
    generating()
    known = {
        int(row[1]) // 2: Q(row[5])
        for row in map(str.split, (here / "line_six.log").read_text().splitlines())
        if row and row[0] == "coefficient" and row[3] == "2"
    }
    assert sorted(known) == list(range(3, 10))
    odd = total = Q()
    for k in range(1, 31):
        odd += Q(1, 2 * k - 1)
        step = Q(k - 1, 9) - Q(1, 2) + odd / (2 * k) + (odd - 1) / (2 * k + 2)
        assert step > 0 if k >= 3 else step == 0
        total += step
        if k in (3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 15, 20, 30):
            a, b, c = (
                moment(k, f, w) for f, w in zip(phases, (wa, wb, wb), strict=True)
            )
            assert Q(2 * k - 1, 3) * (7 * (b + c) - a) == step
            coeff = total / (4**k * factorial(2 * k + 1))
            if k in known:
                assert coeff == known[k]
            print("k", k, "triangles", a, b, c, "step", step, "line", coeff, flush=True)
    print("matched both ordered recursions", len(known))
    assert Q(7, 24) - Q(1, 8) == Q(1, 6)
    print("symmetric leading limit", Q(1, 18))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    main()
