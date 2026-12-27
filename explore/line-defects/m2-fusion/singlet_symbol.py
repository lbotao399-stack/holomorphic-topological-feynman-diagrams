"""Two defining lines. Compare the Weyl coefficients with direct Dunkl action."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from math import comb, factorial, perm, prod


def kappa(h):
    return Q(1, h) if h % 2 else Q(-1, h + 1)


@cache
def contractions(m, ell, j, omega):
    """One relative multiplication at a time. Strip (beta/4)^j and ell falling j."""
    if j == 0:
        return 1
    if j > min(m, ell):
        return 0
    return contractions(m - 1, ell, j, omega) + (
        1 + omega * kappa(m + ell - 2 * j + 1)
    ) * contractions(m - 1, ell, j - 1, omega)


@cache
def relative(m, ell, j, omega):
    """Closed relative coefficient R_j, with the two endpoints of even degree."""
    assert m % 2 == ell % 2 == 0 and j <= min(m, ell)
    v = 2 * omega - omega**2
    d = m + ell - 2 * j + 3
    result = 0
    for a in range(j // 2 + 1):
        result += Q(perm(j, 2 * a), 2**a * factorial(a)) * prod(
            (v + 4 * b * (b + 1)) / ((m - 1 - 2 * b) * (ell - 1 - 2 * b) * (d + 2 * b))
            for b in range(a)
        )
    assert comb(m, j) * result == contractions(m, ell, j, omega)
    return result


def projected(n, beta, omega):
    """Coefficients of Weyl((P*r-u*Y)^power), including the free constant."""
    out = {}
    for d in range(1, n + 1, 2):
        power = n - d
        total = sum(
            Q((-1) ** j * comb(power, x), factorial(j) * factorial(d - j))
            * relative(x + j, power - x + j, j, omega)
            for j in range(d + 1)
            for x in range(j % 2, power + 1, 2)
        )
        out[power] = (
            Q(
                8 * (n + 1) * factorial(n) ** 2,
                beta**2 * factorial(power + 1) * factorial(power),
            )
            * Q(beta, 4) ** d
            * total
        )
    return out


def check_coefficients(n, k, tau):
    beta = -2 * k  # epsilon_1 = 2 keeps the individual Dunkl words integral.
    omega = Q(2 * tau, k)
    free = Q(2 * factorial(n + 1) * beta ** (n - 2), 2 ** (n - 1))
    bare = projected(n, beta, Q(0))
    assert bare[0] == free and not any(bare[p] for p in bare if p)
    actual = projected(n, beta, omega)
    assert actual[n - 1] == 0
    for power in range(0, n - 1, 2):
        assert tau * (actual[power] - bare[power]) < 0
    highest = (actual[n - 3] - bare[n - 3]) * Q(beta, 2) ** (n - 3)
    assert highest == comb(n, 2) * beta ** (n - 2) * (2 * omega - omega**2)
    return actual


def compare_actions(k):
    beta = -2 * k

    @cache
    def words(p, q, a, b):
        """Unaveraged words in P+Y and u+r on u^a r^b, before summing sites."""
        if p == q == 0:
            return {(a, b): 1}
        out = Counter()
        if p:
            for (i, j), c in words(p - 1, q, a, b).items():
                if i:
                    out[i - 1, j] -= k * i * c
                if j:
                    out[i, j - 1] -= (k * j + 1 - (-1) ** j) * c
        if q:
            for (i, j), c in words(p, q - 1, a, b).items():
                out[i + 1, j] += c
                out[i, j + 1] += c
        return out

    def product(p, q, a, b):
        # The second site is reflection of the first. Their sum selects equal parity.
        weight = Q(2, beta * comb(p + q, p)) ** 2
        for (i, j), c in words(q, p, a, b).items():
            if (j - b) % 2:
                continue
            for (r, s), e in words(p, q, i, j).items():
                if (s - j) % 2 == 0:
                    yield (r, s), weight * c * e

    @cache
    def ordered(p, q, degree, relative_pair):
        """Weyl average in one pair, independently of the two-site words."""
        if degree < 0:
            return 0
        if p == q == 0:
            return 1
        derivative = -k * degree - relative_pair * (1 - (-1) ** degree)
        result = 0
        if p:
            result += p * derivative * ordered(p - 1, q, degree - 1, relative_pair)
        if q:
            result += q * ordered(p, q - 1, degree + 1, relative_pair)
        return Q(result, p + q)

    count = 0
    for n in range(3, 14, 2):
        predicted = {tau: check_coefficients(n, k, tau) for tau in (-1, 1)}
        for degree in range(8):
            for b in range(degree + 1):
                a = degree - b
                difference = Counter()
                for i in range(n + 1):
                    weight = (-1) ** i * comb(n, i)
                    for key, c in product(n - i, i, a, b):
                        difference[key] += weight * c
                    for key, c in product(i, n - i, a, b):
                        difference[key] -= weight * c
                for power, value in predicted[(-1) ** b].items():
                    for i in range(power + 1):
                        difference[a - power + 2 * i, b + power - 2 * i] -= (
                            value
                            * (-1) ** i
                            * comb(power, i)
                            * ordered(power - i, i, a, False)
                            * ordered(i, power - i, b, True)
                        )
                assert not any(difference.values()), (k, n, a, b, difference)
                count += 1
    words.cache_clear()
    ordered.cache_clear()
    print(
        "K",
        k,
        "direct Dunkl actions",
        count,
        "odd n 3 through 13, input degree 0 through 7",
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    for k in (2, 3, 5):
        compare_actions(k)
        for n in range(15, 24, 2):
            for tau in (-1, 1):
                check_coefficients(n, k, tau)
    print(
        "free constant, leading term, signs and relative recurrence agree through n = 23"
    )
