"""Two defining lines. Exact rotation singlets as differential operators over Q[K]."""

from collections import defaultdict
from functools import cache
from math import comb, factorial

from flint import fmpq, fmpq_poly

K = fmpq_poly([0, 1])


@cache
def site(a, b, c, d):
    """
    First site acting on u^c r^d. Sum all orderings of a momenta and b positions.
    Write the coefficient of (-epsilon_1/2)^a. No exchange projection yet.
    """
    if a == b == 0:
        return ((c, d, fmpq_poly([1])),)
    out = defaultdict(fmpq_poly)
    if a:
        for u, r, v in site(a - 1, b, c, d):
            if u:
                out[u - 1, r] += K * u * v
            if r:
                out[u, r - 1] += (K * r + 2 * (r % 2)) * v
    if b:
        for u, r, v in site(a, b - 1, c, d):
            out[u + 1, r] += v
            out[u, r + 1] += v
    return tuple((u, r, v) for (u, r), v in out.items())


def singlet(n, c, d):
    """K^2 times the singlet in units of epsilon_1^(n-2), acting on u^c r^d."""
    out = defaultdict(fmpq_poly)
    for i in range(n + 1):
        # Commutator doubles the first product. Each site sum projects parity
        # and doubles the result. One binomial remains in the denominator.
        w = fmpq(8 * (-1) ** (n + i), 2**n * comb(n, i))
        for u, r, v in site(i, n - i, c, d):
            if (r - d) % 2:
                continue
            for p, q, t in site(n - i, i, u, r):
                if (q - r) % 2 == 0:
                    out[p, q] += v * t * w
    return {k: v for k, v in out.items() if v}


def angular(state):
    """The operator K J in the two polynomial coordinates."""
    out = defaultdict(fmpq_poly)
    for (u, r), v in state.items():
        if u:
            out[u - 1, r + 1] += K * u * v
        if r:
            out[u + 1, r - 1] -= (K * r + 2 * (r % 2)) * v
    return out


def polynomial(n, parity):
    """Coefficients in ascending powers of -K^2 J^2, including the free part."""
    k = K * (-1) ** parity
    if n == 3:
        scale = -12
        coeffs = [1]
    elif n == 5:
        scale = 10
        coeffs = [1 + 3 * k - 10 * k**2, 4]
    elif n == 7:
        scale = fmpq(-28, 5)
        coeffs = [
            1 + 10 * k - 32 * k**2 - 39 * k**3 + 285 * k**4,
            12 + 18 * k - 75 * k**2,
            15,
        ]
    elif n == 9:
        scale = fmpq(18, 7)
        coeffs = [
            1
            + 21 * k
            - 41 * k**2
            - 705 * k**3
            + 3694 * k**4
            + 2574 * k**5
            - 14364 * k**6,
            24 + 120 * k - 836 * k**2 + 468 * k**3 + 5684 * k**4,
            84 + 84 * k - 196 * k**2,
            56,
        ]
    else:
        raise ValueError(n)
    prefactor = K * (k - 1) * scale
    out = [prefactor * c for c in coeffs]
    out[0] -= K**n * fmpq(2 * factorial(n + 1), 2 ** (n - 1))
    return out


def expected(n, c, d):
    out = defaultdict(fmpq_poly)
    state = {(c, d): fmpq_poly([1])}
    for i, t in enumerate(polynomial(n, d % 2)):
        if i:
            state = angular(angular(state))
        for key, v in state.items():
            out[key] += (-1) ** i * t * v
    return {key: v for key, v in out.items() if v}


def main():
    if not __debug__:
        raise RuntimeError("enable assertions")
    for n in (3, 5, 7, 9):
        for parity in (0, 1):
            count = 0
            for a in range(n + 1):
                for b in range(n + 1 - a):
                    d = 2 * b + parity
                    left = singlet(n, a, d)
                    right = expected(n, a, d)
                    assert left == right, (n, a, d, left, right)
                    count += 1
            coeffs = polynomial(n, parity)
            print("singlet", n, "exchange", (-1) ** parity, "jet tests", count)
            print("K^2 times coefficients, x=K")
            for j, coeff in enumerate(coeffs):
                print("(-K^2 J^2)^", j, coeff)
            if n >= 5:
                assert coeffs[-1] * (-1) ** ((n - 3) // 2) == (
                    -2 * n * (n - 1) * K * (K * (-1) ** parity - 1)
                )
            site.cache_clear()
    print("Both exchange channels passed over Q[K].")


if __name__ == "__main__":
    main()
