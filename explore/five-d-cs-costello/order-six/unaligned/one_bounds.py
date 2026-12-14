"""Exact rational enclosures for the length-four angular constant."""

from fractions import Fraction as F
from functools import cache
from math import isqrt

FLIP = str.maketrans("scxtl", "csxlt")
WORDS = {"sxtc": 1, "sctx": 1, "stxc": 2, "stcx": 2}


def bracket(bits=128):
    n = 4 * (bits + 20)
    scale = 1 << (bits + 20)
    y = isqrt(2 * scale * scale) - scale

    @cache
    def coeffs(word):
        if not word:
            return (F(1),) + (F(),) * n
        f = coeffs(word[1:])
        op = word[0]
        result = [F()]
        # Coefficients of y times the derivative.
        for k in range(1, n + 1):
            d2 = (k - 2) * result[k - 2] if k >= 2 else F()
            d4 = (k - 4) * result[k - 4] if k >= 4 else F()
            if op == "s":
                c = f[k]
            if op == "c":
                c = 2 * f[k - 1] + d2
            if op == "x":
                c = 2 * f[k - 1] - d2
            if op == "t":
                c = (4 * f[k - 2] if k >= 2 else F()) + d4
            if op == "l":
                c = f[k] - (f[k - 2] if k >= 2 else F()) - d2
            result.append(c / k)
        return tuple(result)

    @cache
    def val(word):
        assert not word or word[-1] not in "sl"
        a = 0
        for c in reversed(coeffs(word)):
            a = a * y // scale + c.numerator * scale // c.denominator
        return F(a, scale)

    total = 0
    for word, weight in WORDS.items():
        for i in range(5):
            total += weight * val(word[:i][::-1].translate(FLIP)) * val(word[i:])
    error = 2**14 * (F(83, 100) ** n + F(1, scale))
    assert error < F(1, 2 ** (bits + 1))
    return total - error, total + error


if __name__ == "__main__":
    d = 10**38
    lo, hi = bracket(136)
    assert int(lo * d) == int(hi * d)
    print(int(lo * d), d)
