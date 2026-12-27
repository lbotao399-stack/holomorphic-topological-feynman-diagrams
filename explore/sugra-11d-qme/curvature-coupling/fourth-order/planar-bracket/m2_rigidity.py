"""Low transverse relations on polynomial moments and finite jets of the M2 action."""

from itertools import product
from math import comb, factorial

import sympy as sp
from flint import fmpq as Q
from flint import fmpq_mpoly_ctx


def triangle():
    count = 0
    for d in range(3, 31):
        weights = []
        for j in range(d - 2):
            k = d - 3 - j
            # Integrate the ordered triangle first in its inner variable.
            outer = sum(Q((-1) ** i * comb(k + 1, i), j + 3 + i) for i in range(k + 2))
            raw = 3 * factorial(d) * outer / (factorial(j) * factorial(k))
            assert raw == Q(3 * (j + 1) * (j + 2) * (k + 1), d + 1)
            weights.append(raw)
        for j, raw in enumerate(weights):
            k = d - 3 - j
            assert (raw + weights[k]) / 2 == Q(3, 2) * (j + 1) * (k + 1)
            count += 1
    print("ordered triangle and symmetrized mode splits", count)
    u, v = sp.symbols("u v")
    for m in range(1, 11):
        n = 2 * m + 1
        s = sp.cancel((u**n - v**n) / (u - v))
        c = s.diff(u, m).diff(v, m).subs({u: 0, v: 0}) / factorial(n)
        assert c == sp.Rational(factorial(m) ** 2, factorial(n))
        assert (n > m + 2) == (m > 1)
    print("confluent diagonal top orders", *range(3, 22, 2))


def symbols():
    h, a, b, z = sp.symbols("h a b z", nonzero=True)
    c = -a - b
    sig = a * b * c
    second = a**2 + a * b + b**2
    lhs = h - 3 * h / 4 - second / (4 * h) - sig / (4 * h**2)
    assert sp.cancel(4 * h**2 * lhs - (h - a) * (h - b) * (h - c)) == 0
    for x, y in product((a, b, c), repeat=2):
        potential = 2 * sig / (x * y * z**2)
        assert sp.cancel(potential.diff(z) + 4 * sig / (x * y * z**3)) == 0
        assert sp.cancel(2 * potential + z * potential.diff(z)) == 0
    print("cubic roots and potential derivatives passed")


def jets(h, a, b, potential=True):
    """Apply the commutators in their original order to two test states."""
    c = -a - b
    sigma2, sigma3 = a**2 + a * b + b**2, a * b * c
    n = len(h)
    pos = [1, 5, 8, 13][:n]
    ctx = fmpq_mpoly_ctx.get([f"x{i}" for i in range(n)])
    X = ctx.gens()
    Z = [x + t for x, t in zip(X, pos, strict=True)]
    V = ctx.constant(0)
    if potential:
        for i in range(n):
            for j in range(i):
                V += sum(
                    Q(2 * sigma3 * (k + 1), h[i] * h[j] * (pos[i] - pos[j]) ** (k + 2))
                    * (X[j] - X[i]) ** k
                    for k in range(7)
                )

    def cut(p, d):
        return ctx.from_dict({e: w for e, w in p.to_dict().items() if sum(e) <= d})

    def H(p, d):
        return cut(
            sum(h[i] * p.derivative(i).derivative(i) for i in range(n))
            + cut(V, d) * cut(p, d),
            d,
        )

    def value(g):
        return g(*([0] * n))

    def mu(k):
        return sum(z**k / v for z, v in zip(Z, h, strict=True))

    def adj(g, p, length):
        total = 0
        for j in range(length + 1):
            f = p
            for i in range(j):
                f = H(f, 2 * (length - i - 1))
            f = cut(g * f, 2 * (length - j))
            for i in range(length - j):
                f = H(f, 2 * (length - j - i - 1))
            total += (-1) ** j * comb(length, j) * value(f)
        return total

    count = failures = 0
    for q in [0, 1]:
        p = (1 + q * sum((i + 1) * x for i, x in enumerate(X))) ** 6
        for d in range(9):
            lhs = (
                adj(mu(3), cut(mu(d) * p, 6), 3) - value(mu(d)) * adj(mu(3), p, 3)
            ) / 48
            rhs = Q(3, 4 * (d + 1)) * adj(mu(d + 1), p, 2)
            if d >= 3:
                rhs += Q(sigma2 * d * (d - 1) * (d - 2), 4) * value(mu(d - 3))
                rhs += Q(3 * sigma3, 2) * sum(
                    (j + 1) * (d - 2 - j) * value(mu(j)) * value(mu(d - 3 - j))
                    for j in range(d - 2)
                )
            count += 1
            failures += int(lhs != rhs)
    assert (failures == 0) == potential
    print(
        "active jets", *h, "potential", potential, "cases", count, "residuals", failures
    )


if __name__ == "__main__":
    assert __debug__
    triangle()
    symbols()
    for weights in ((2, 3), (2, 2, -5), (2, 3, -5), (-5, 3, 2, 3)):
        jets(weights, 2, 3)
    jets((2, 3, -5), 2, 3, False)
    # Total charge is zero for weights 2, 2, -1.
    jets((2, 2, -1), 2, -1)
