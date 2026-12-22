"""Spinor Jacobi contraction on the skew Clifford words of dimension sixteen."""

from collections import Counter
from itertools import combinations


def multiply(left, right):
    result = left ^ right
    sign = 1
    while left:
        low = left & -left
        if ((low - 1) & right).bit_count() % 2:
            sign = -sign
        left ^= low
    return sign, result


def mask(indices):
    return sum(1 << i for i in indices)


dimension = 16
volume = (1 << dimension) - 1
generators = tuple(mask(x) for x in combinations(range(dimension), 2))
assert multiply(volume, volume) == (1, 0)


def contract(word):
    scalar = crossed = chiral = 0
    for pair in generators:
        first, product = multiply(pair, word)
        second, output = multiply(product, pair)
        assert output == word
        crossed += 2 * first * second
        if not product:
            assert word == pair
            scalar -= 128 * first
        if product == volume:
            # Restrict both appearances of the volume to one chirality.
            sign, dual = multiply(pair, volume)
            assert dual == word
            chiral -= 128 * first * sign
    return scalar, crossed, chiral


if __name__ == "__main__":
    assert __debug__
    counts = Counter()
    for word in range(1 << dimension):
        k = word.bit_count()
        if k % 4 != 2:
            continue
        scalar, crossed, chiral = contract(word)
        assert crossed == dimension - (dimension - 2 * k) ** 2
        assert scalar == 128 * int(k == 2)
        assert not (scalar + crossed + chiral)
        assert k == 14 or not (scalar + crossed)
        counts[k, scalar, crossed, chiral] += 1
    print("Clifford degree, scalar, crossed, volume, words (four times)")
    for key, count in sorted(counts.items()):
        print(*key, count)
    assert sum(counts.values()) == 2 * (128 * 127 // 2)
