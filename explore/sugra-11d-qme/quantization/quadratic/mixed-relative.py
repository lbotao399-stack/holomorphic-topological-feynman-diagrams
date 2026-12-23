"""The relative seven-input dimension at principal weight 45."""

from itertools import combinations, permutations
from math import comb, gcd, prod
from pathlib import Path
import sys

from flint import fmpz_mod_poly_ctx

weights = (
    Path(__file__).resolve().parents[2]
    / "curvature-coupling"
    / "third-order"
    / "uniqueness"
    / "weight25"
)
sys.path.insert(0, str(weights))
from stabilizer import refined

order, base, weight, length = 37, 64, 45, 7
modulus = (base**order - 1) // (base - 1)
roots = [base**i for i in range(order)]
ring = fmpz_mod_poly_ctx(modulus)
inverse = [0] + [pow(i, -1, modulus) for i in range(1, length + 1)]


def character(z, k):
    """Adams substitution on a single positive letter at every cost."""
    cap = weight // k
    complete = [1] + [0] * (cap // 2 + 4)
    for i in z:
        v = roots[i * k % order]
        for j in range(1, len(complete)):
            complete[j] = (complete[j] + v * complete[j - 1]) % modulus
    dual = sum(roots[-i * k % order] for i in z)
    data = [0] * (cap + 1)
    for i in range(1, cap + 1):
        j = (i + 2) // 2
        if i % 2:
            data[i] = complete[j + 1] * complete[1] - complete[j + 2]
        else:
            data[i] = (-1) ** (k - 1) * (complete[j] * dual - complete[j - 1])
    return ring(data).inflate(k)


def evaluate(z):
    """Weyl density times the Euler characteristic in length seven."""
    single = [None] + [character(z, k) for k in range(1, length + 1)]
    words = [ring([1])]
    for m in range(1, length + 1):
        terms = (words[m - k].mul_low(single[k], weight + 1) for k in range(1, m + 1))
        words.append(sum(terms, ring([])) * inverse[m])
    numerator = prod(ring([1, 0, -roots[i]]) for i in z)
    denominator = prod(
        ring([1, roots[(-i - j) % order]]) for i, j in combinations(z, 2)
    )
    density = prod(1 - roots[(i - j) % order] for i, j in permutations(z, 2))
    support = numerator.mul_low(
        denominator.inverse_series_trunc(weight + 1), weight + 1
    )
    value = int(words[length].mul_low(support, weight + 1)[weight])
    return density * value % modulus


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions")
    assert gcd(modulus, 120 * order) == 1
    assert all(gcd(modulus, a - 1) == 1 for a in roots[1:])
    assert 2 * 32 * comb(48, 10) * (weight * 5 * comb(28, 4)) ** length < modulus
    total, count = 0, 0
    for z in combinations(range(order), 5):
        if sum(z) % order:
            continue
        total += evaluate(z)
        count += 1
    assert count * order == comb(order, 5)
    chi = total * pow(order**4, -1, modulus) % modulus
    if 2 * chi > modulus:
        chi -= modulus
    print("torsion points up to permutation", count, "Laurent Euler", chi)
    low = [sum(v for _, v in refined(length, b, 9)) for b in range(-2, 12)]
    assert low[:3] == [0, 0, 0]
    dimension = chi - sum((-1) ** b * v for b, v in enumerate(low[2:]))
    print("puncture b=-2 through 11", *low)
    print("dimension", dimension)
    assert chi == 227 and dimension == 96


if __name__ == "__main__":
    main()
