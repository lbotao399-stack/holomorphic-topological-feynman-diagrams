"""Tangent-conic support. All arithmetic is rational."""
from fractions import Fraction as F
from itertools import product


def letters(pairing):
    # (cost, species, R exponent, z exponent)
    for p, k in product(range(16), range(46)):
        if (p, k) != (0, 1) and (not pairing or p or not k):
            yield (3 * p + k - 1, "Z", p, k)
        if pairing < 2 or p or not k:
            yield (3 * p + k, "Y", p, k)


def minimum(pairing, n):
    return sum(v[0] for v in sorted(letters(pairing))[:n])


for j in range(3):
    g, budget = 7 + 4 * j, 14 + 5 * j
    costs = [minimum(p, g + i) for i, p in enumerate((2, 2, 1, 0))]
    print("g", g, "cost", budget, "minima on a,b,c,regular", *costs)
    assert min(costs) > budget
    if g == 15:
        assert minimum(0, g) > budget
        print("without replacement", minimum(0, g))


# The normal series have z-reparametrization factors 1-D.
for j in (1, 2, 3):
    factors = []
    for w in (-2 * j, 3 - 2 * j, 6 - 2 * j):
        factors.append(1 - F(w, 6))
    print("degree", j, "factors", *factors, "current", -2 * j, 4 * j - 3)


# Lengths at infinity. v is the local parameter, w=1. In the first case
# u starts at -v^2/2 and z starts in v^4, in the second u starts at
# -v^2/2 and Bz starts in v^3. Compute the two remaining leading terms.
u2 = -F(1, 2)
bz3 = -2 * u2
print("infinity coefficients", 2 * u2, u2**2 + bz3)
assert 2 * u2 == -1 and u2**2 + bz3 == F(5, 4)
for name, weights in [
    *[("A" + str(i), [F(1, 2)] * 3 + [F(1, i + 1)]) for i in range(1, 6)],
    ("D4", [F(1, 2)] * 2 + [F(1, 3)] * 2),
    ("D5", [F(1, 2)] * 2 + [F(3, 8), F(1, 4)]),
]:
    total = sum(weights)
    mu = 1
    for a in weights:
        mu *= 1 / a - 1
    print(name, "length", mu, "divergence", total, "residual", 3 * total - F(9, 2))
    assert mu == int(name[1:]) and 3 * total > F(9, 2)
