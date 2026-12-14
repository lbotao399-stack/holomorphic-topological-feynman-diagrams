"""Column norm bounds for amplified parallel paths."""

from math import factorial, comb, prod
from fractions import Fraction as Q
from hashlib import sha256
from flint import fmpz_poly as P
import json


def low(n):
    l = 4 * n
    # Exact denominator l^n (H+n)_n with H=2n-2+x.
    Z = P([3 * n - 2, 1])
    D = [1, 0]
    for j in range(2, n + 1):
        D.append((j - 1) * (D[-1] + D[-2]))
        assert D[-1] == sum(
            (-1) ** i * factorial(j) // factorial(i) for i in range(j + 1)
        )
    A = 2 * P([l, -l]) ** n
    S = sum(
        comb(n, d) * D[d] * (P([1, l + n - 3]) ** d) * (P([l, -l + n - 1]) ** (n - d))
        for d in range(n + 1)
    )
    T = A - S
    R = sum(
        int(T[j]) * prod((Z + a for a in range(j, n)), start=P([1]))
        for j in range(n + 1)
    )
    assert R.degree() == n and min(R.coeffs()) > 0
    coeff = [int(v) for v in R.coeffs()]
    return dict(
        n=n, min=min(coeff), sha256=sha256(json.dumps(coeff).encode()).hexdigest()
    )


def high():
    rows = []
    for a in (Q(9, 16), Q(167, 250)):
        G = sum((-a) ** j / factorial(j) for j in range(5)) / (1 - a)
        c = Q(40, 118)
        M = (
            1 - Q(3, 16) + Q(9, 512) + c * (1 + c) * a * a / (1 - a) / 40
            if a > Q(9, 16)
            else Q(1)
        )
        assert G * M < 2 * (1 - c)
        rows.append([str(x) for x in [a, G, M, G * M, 2 * (1 - c)]])
    return rows


if __name__ == "__main__":
    print(
        json.dumps(dict(small=[low(n) for n in range(2, 40)], large=high()), indent=1)
    )
