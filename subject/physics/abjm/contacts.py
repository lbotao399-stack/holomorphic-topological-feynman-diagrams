"""Higher ABJM marked coefficients, filtration and formal torsion.

Fan integration and signs are checked separately. Compare the proposed
block decomposition with untransformed rational matrices modulo hbar^a.
"""

import sys
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, permutations, product
from math import comb, factorial, prod
from random import Random

from jets import ROOT, padd, ranks

sys.path.insert(0, str(ROOT / "explore" / "fans-ht" / "verify"))
import vlib as v


def density(n, rng):
    """Test the signed Pfaffian form at unequal, strictly positive times."""
    G, C = v.fan_cycles(n)
    u, w = v.rand_r(n, rng, 37)
    t = v.t_of_r(n, u, w)
    for q in (1, -2):
        lam = [3] + [0] * (n - 1) + [q]
        ratio, rad = v.brute_density(G, C, t, [lam], 1)
        value = ratio * abs(v.jac_det(n, u, w))
        # Compare signed squares to eliminate the square roots.
        leading = F(prod(range(1, n, 2)), 2 ** (n // 2)) * (3 * q) ** (n // 2)
        square = leading**2 * w[n] ** (n - 2) / u[n]
        for j in range(1, n):
            square *= u[j] ** (n - 1 - j) * w[j] * (1 - w[j]) ** (j - 2)
        assert (value > 0) == (leading > 0) and value**2 == square * rad


def gamma(q):
    """Gamma(q/2) as (rational, exponent of sqrt(pi))."""
    if q % 2:
        return F(prod(range(1, q, 2)), 2 ** (q // 2)), 1
    return F(factorial(q // 2 - 1)), 0


def integrate(n):
    m = n // 2
    rational = F(prod(range(1, n, 2)), 2**m)
    weights = Counter()
    for i in range(1, n):
        rational *= F(2, n + 1 - i)
        weights.update([3, i])
        weights[3 + i] -= 1
    weights.update([1, n, 2])
    weights[n + 3] -= 1
    power = 0
    for x, k in weights.items():
        val, e = gamma(x)
        rational *= val**k
        power += k * e
    assert power == n and rational == F(2**n, (n + 1) * factorial(n) ** 2)
    return rational


def odd_sign(path):
    """Reapply all ordered left derivatives to the *unsorted* string.

    Each path step contracts phi_i with the next psi. Unit contractions
    with even letters only require removal of the odd partner.
    """
    r = len(path)
    letters = [(k, j) for j in range(r) for k in ("s", "psi")] + [
        ("b", j) for j in range(r)
    ]
    diffs = []
    for j, next_j in pairwise(path):
        diffs.extend([("psi", next_j), ("b", j)])
    diffs.append(("b", path[-1]))
    sign = 1
    for x in reversed(diffs):
        sign *= (-1) ** letters.index(x)
        letters.remove(x)
    sign *= (-1) ** (r - 1 - path[0])
    return sign


def path_tests():
    rng = Random(20261220)
    count = 0
    for n in range(0, 41, 2):
        r = n + 1
        path = range(r)
        tests = (
            permutations(path)
            if n <= 6
            else [path] + [rng.sample(path, r) for _ in range(15)]
        )
        for order in tests:
            assert odd_sign(order) == 1
            count += 1
        value = F(1) if not n else integrate(n) * factorial(r)
        assert value == F(2**n, factorial(n))
        if n <= 8:
            print("marks", r, "loops", n, "hatted coefficient", value)
    print("through 40 loops, signed orders", count)
    for n in [2, 4, 6]:
        density(n, rng)
    print(
        "signed Pfaffian densities verified at loops 2 4 6, both signs of endpoint product"
    )


def choices(mask, count):
    for positions in combinations(
        [j for j in range(mask.bit_length()) if mask >> j & 1], count
    ):
        yield sum(1 << j for j in positions)


def raw(R, active):
    """Matrix on fixed occupied species, one of b or s for each active mark.

    The power of (hbar/(2 pi)) is stored in the third key. Factoring out
    pi by source and target weights preserves ranks at all truncations.
    """
    full = (1 << R) - 1
    table = {}
    for sources, letters in product(range(1 << R), range(1 << len(active))):
        col = {}
        for i, m in enumerate(active):
            if letters >> i & 1:
                continue
            sign = -((-1) ** ((letters & ((1 << i) - 1)).bit_count()))
            for extra in choices(full ^ sources, 2 * m + 1):
                key = sources | extra, letters | (1 << i), 2 * m
                padd(col, key, F(sign, factorial(2 * m)))
        table[sources, letters] = col
    for col in table.values():
        square = {}
        for (s, f, d), a in col.items():
            for (t, g, e), b in table[s, f].items():
                padd(square, (t, g, d + e), a * b)
        assert not square
    return table


def truncated(table, a):
    for col in table.values():
        for j in range(a):
            yield {(s, f, d + j): c for (s, f, d), c in col.items() if d + j < a}


def jordan(R, length):
    return sum(min(comb(R, j), comb(R, j + length)) for j in range(R + 1 - length))


def rank_tests():
    checks = 0
    for R in range(1, 8):
        indices = list(range((R + 1) // 2))
        for size in range(1, min(3, len(indices)) + 1):
            for active in combinations(indices, size):
                table = raw(R, active)
                m = active[0]
                prediction = (1 << (size - 1)) * jordan(R, 2 * m + 1)
                for a in sorted({1, 2 * m, 2 * m + 1, 2 * m + 3} - {0}):
                    got = ranks(truncated(table, a))
                    assert got == prediction * max(0, a - 2 * m), (
                        R,
                        active,
                        a,
                        got,
                        prediction,
                    )
                    checks += 1
                if R == 7 and size == 2:
                    print(
                        "seven marks, modes",
                        active,
                        "rank",
                        prediction,
                        "power",
                        2 * m,
                        "free",
                        len(table) - 2 * prediction,
                    )
    print("untransformed truncation ranks", checks, "all agree")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    path_tests()
    rank_tests()
