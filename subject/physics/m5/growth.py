"""Check primitive character products, generic mode interpolation and real minima."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, pairwise, permutations, product
from math import factorial, gcd, isqrt, prod


def multiply_hilbert(series, grade, power):
    """Multiply modulo the truncation by (1-x^grade)^(-power)."""
    if power < 0:
        for _ in range(-power):
            for j in range(len(series) - 1, grade - 1, -1):
                series[j] -= series[j - grade]
    else:
        for _ in range(power):
            for j in range(grade, len(series)):
                series[j] += series[j - grade]


def numerator(n, m, label, depth):
    # Direct affine alternating sum. Twice the shifted coordinates times q
    # give integers. The translation index beta has sum zero.
    q = n + m
    rho = [n - 1 - 2 * i for i in range(n)]
    shifted = [rho[i] + 2 * label[i] for i in range(n)]
    base = sum((q * rho[i] - n * shifted[i]) ** 2 for i in range(n))
    scale = 8 * n * q
    radius = base + depth * scale
    result = [0] * (depth + 1)

    def visit(order, sign, i, used, norm):
        if i == n:
            if not used:
                degree, remainder = divmod(norm - base, scale)
                assert remainder == 0 and 0 <= degree <= depth
                result[degree] += sign
            return
        offset = q * rho[order[i]] - n * shifted[i]
        step = 2 * q * n
        bound = isqrt(radius - norm)
        for j in range(-((bound + offset) // step), (bound - offset) // step + 1):
            if i == n - 1 and used + j:
                continue
            visit(order, sign, i + 1, used + j, norm + (offset + step * j) ** 2)

    for order in permutations(range(n)):
        sign = (-1) ** sum(i > j for i, j in combinations(order, 2))
        visit(order, sign, 0, 0, 0)
    return result


def labels(n, m):
    # All traceless dominant integral lists of spread at most m.
    for x in combinations(range(n + m - 1, -1, -1), n):
        minimum = x[-1]
        if minimum:
            continue
        y = [value - (n - i - 1) for i, value in enumerate(x)]
        mean, rem = divmod(sum(y), n)
        if not rem:
            yield tuple(z - mean for z in y)


def primitive(n, m, depth, counts):
    q = n + m
    total = 0
    for label in labels(n, m):
        residues = {(z + n - 1 - i) % q for i, z in enumerate(label)}
        assert len(residues) == n
        powers = [0] + [
            n - 1 - len(residues & {(z + r) % q for z in residues}) for r in range(1, q)
        ]
        assert min(powers) == 0 and sum(powers) == (n - 1) * (m - 1)
        expected = [1] + [0] * depth
        for j in range(1, depth + 1):
            multiply_hilbert(expected, j, powers[j % q] - n + 1)
        assert expected == numerator(n, m, label, depth)
        if not any(label):
            sums = Counter(i + j for i in range(1, n) for j in range(1, m))
            assert powers == [sums[i] for i in range(q)]
        total += 1
    assert total * q * factorial(n) * factorial(m) == factorial(q)
    counts["primitive labels"] += total
    counts["alternating-sum coefficients"] += total * (depth + 1)


def falling(x, n):
    return prod(x - j for j in range(n))


def words(n, g, counts):
    # Include raising, neutral and lowering modes on every block.
    size = n * g
    velocities = [2 * i - g + 1 for i in range(g)]
    modes = [(0, 0)] + [(r, d) for r in range(1, n + 1) for d in (-1, 0, 1)]
    for which in range(g):
        multiplier = prod(
            (v - velocities[which]) ** n for i, v in enumerate(velocities) if i != which
        )
        for word in product(modes, repeat=g):
            for p in range(n + 1):
                # Evaluate independently on successive powers z^P from right to left.
                values = []
                for t in range(size + 1):
                    power = -t * velocities[which] + n * (g - which - 1) + p
                    value = 1
                    for i in reversed(range(g)):
                        r, d = word[i]
                        power += t * velocities[i]
                        value *= falling(power, n - r)
                        power -= n - r
                        power += d - r - t * velocities[i]
                    values.append(value)
                # The finite differences test degree and exact leading coefficient.
                for _ in range(size - n):
                    values = [y - x for x, y in pairwise(values)]
                expected = 0
                if all(i == which or r == 0 for i, (r, _) in enumerate(word)):
                    expected = falling(p, n - word[which][0]) * multiplier
                assert set(values) == {factorial(size - n) * expected}
                counts["block interpolation tests"] += 1


def check_pair(size, other, depth, counts):
    g = gcd(size, other)
    n, m = size // g, other // g
    q = n + m
    # Compute the lightest real primitive list and the shifted integer minimum.
    real = [Fraction(2 * i + 1 - n, 2 * n) for i in range(n)] * g
    if g % 2 == 0 and n % 2 and m % 2:
        integer = [
            x + Fraction(1 if i < size // 2 else -1, 2 * n) for i, x in enumerate(real)
        ]
    else:
        integer = real[:]
    a = Fraction(m, n)
    nearest = []
    for i in range(size):
        center = a * Fraction(size - 1 - 2 * i, 2)
        frac = center % 1
        nearest.append(
            -frac
            if frac < 1 - frac or (frac == 1 - frac and i < size // 2)
            else 1 - frac
        )
    assert sum(nearest) == 0 and sorted(nearest) == sorted(integer)
    constant = -size * (size * size - 1) * a * a / (24 * (1 + a))
    h_real, h_int = [
        sum(x * x for x in row) / (2 * (1 + a)) + constant for row in (real, integer)
    ]
    c = (size - 1) * (1 - size * (size + 1) * a * a / (1 + a))
    exponent = g - 1 + Fraction(g * (n - 1) * (m - 1), q)
    assert (
        c - 24 * h_real
        == exponent
        == Fraction(size * other - size - other + g * g, size + other)
    )
    assert h_int - h_real == (
        Fraction(g, 8 * q) if g % 2 == 0 and n % 2 and m % 2 else 0
    )
    # Below the first null line, and on that line, the vacuum rank is known.
    # For n=1 the ordinary vacuum is already simple.
    primitive_powers = Counter(i + j for i in range(1, n) for j in range(1, m))
    generic = [1] + [0] * depth
    vacuum = [1] + [0] * depth
    for j in range(1, depth + 1):
        multiply_hilbert(generic, j, g - 1 + g * primitive_powers[j % q])
        multiply_hilbert(vacuum, j, min(j, size) - 1)
    if n > 1 and other + 1 <= depth:
        vacuum[other + 1] -= 1
    stop = min(depth, other + 1) if n > 1 else depth
    upper = vacuum.copy()
    for j in range(1, size):
        multiply_hilbert(upper, j, size - j)
    for j in range(stop + 1):
        assert vacuum[j] <= generic[j] <= upper[j]
        counts["vacuum grade comparisons"] += 1
    counts["rank pairs"] += 1
    counts["integer gaps"] += int(h_int != h_real)
    if (size, other) in {
        (2, 2),
        (4, 6),
        (6, 10),
        (9, 12),
        (12, 18),
        (15, 20),
        (18, 30),
    }:
        print(
            f"N={size} M={other} real={h_real} integer={h_int} growth={exponent} lattice={c - 24 * h_int}"
        )
        if size in (4, 6):
            print("  vacuum", vacuum[: stop + 1])
            print("  generic primitive vacua", generic[: stop + 1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    stats = Counter()
    for pair in ((2, 3), (2, 5), (3, 4), (3, 5), (4, 5), (4, 7), (5, 2), (5, 3)):
        primitive(*pair, 24, stats)
    for pair in ((1, 3), (2, 2), (2, 3), (3, 2), (4, 2)):
        words(*pair, stats)
    for size in range(2, 21):
        for other in range(size, 33):
            check_pair(size, other, 36, stats)
    for key, value in sorted(stats.items()):
        print(key, value)
