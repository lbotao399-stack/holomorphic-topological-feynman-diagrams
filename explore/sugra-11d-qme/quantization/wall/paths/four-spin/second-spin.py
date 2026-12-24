"""Finite exterior-support checks for the order-one Hessian and its output."""

from collections import Counter
from itertools import combinations, product

V = tuple(range(16))
full = (1 << len(V)) - 1
planes = tuple((1 << i) | (1 << j) for i, j in combinations(V, 2))


def multiply(word):
    sign, mask = 1, 0
    for factor in word:
        for i in V:
            if (factor >> i) & 1:
                sign *= (-1) ** (mask >> (i + 1)).bit_count()
                mask ^= 1 << i
    return sign, mask


# By orthogonal permutations a word of fixed support can be tested against
# every plane with the support equal to the first k coordinate positions.
degrees = [{0}]
for length in range(1, 6):
    degrees.append(
        {((1 << k) - 1 ^ p).bit_count() for k in degrees[-1] for p in planes}
    )
sym = {k for k in set.union(*degrees) if k % 4 == 0}
assert sym == {0, 4, 8}
print("symmetric kernel exterior degrees", sorted(sym))
cases = []
for skew in range(3):
    for a in range(skew + 1):
        for b in range(skew - a + 1):
            for k in sym:
                if len(V) - k in degrees[a + 2]:
                    cases.append((skew, a, b, k))
assert cases == [(2, 2, 0, 8)]
print("total skews, closed, open, kernel degree", cases)

# For this sole possibility every plane is disjoint from the previous ones.
# Test ordered endpoints and two ordered skew insertions, for one canonical
# eight-letter kernel. Multiplying by the volume on the other path implements
# the complementary degree on a chiral representation.
counts = Counter()
u = (1 << 8) - 1
for first in planes:
    if u & first:
        continue
    for x in planes:
        if (u | first) & x:
            continue
        for y in planes:
            if (u | first | x) & y:
                continue
            last = full ^ (u | first | x | y)
            assert last in planes
            _, closed = multiply([u, first, x, y, last])
            assert closed == full
            _, other = multiply([last, first, full])
            counts[other.bit_count() // 2] += 1
assert counts == {6: 2520}
print("complementary half-degree, ordered plane choices", sorted(counts.items()))

labels = 5 + 2
assert all(17 - m > labels for m in range(labels + 1))
symbols = [
    (m, order)
    for m, order in product(range(6, labels + 1), range(2))
    if m - order < 7 and (m - order) % 2
]
assert symbols == [(6, 1)]
assert max(degrees[5]) < 12
print("remaining associated symbols", symbols, "next contact maximum", max(degrees[5]))

# At an endpoint the marked action replaces an ordinary endpoint.
# An interior mark is additional. The metric costs at most one relative power.
bounds = [
    4 + endpoints + mark + relative
    for endpoints in [1, 2]
    for mark, relative in [(0, 1), (1, 0)]
] + [4 + 2]
assert max(bounds) < 8
print("theta closed trace maximum", max(bounds))

# T trees change the number of vectors by -1, 1, 3; only the hexagon
# can consume spinors. The first tree cannot consume any of its spinors.
hexagon = range(6)
tree = [-1, 1, 3]
cutoffs = {}
for inner, changes in (("all", [*tree, *hexagon]), ("four to two", hexagon)):
    cutoffs[inner] = max(7 - i - j for i, j in product(changes, [*tree, *hexagon]))
assert cutoffs == {"all": 9, "four to two": 8}
print("nested input cutoff, all and four-to-two", *cutoffs.values())
