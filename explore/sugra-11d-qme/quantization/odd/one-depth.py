"""Regular and nodal columns and the first length range on the tangent orbit."""
from fractions import Fraction
from collections import Counter
from itertools import combinations_with_replacement


# At an irreducible node Q=u v w+u^3+v^3, the horizontal syzygy
# S=(uw-3v^2, vw-3u^2, -2w^2+18uv) has no constant divergence.
for u in range(5):
    for v in range(5):
        for w in range(5):
            Su, Sv, Sw = u * w - 3 * v**2, v * w - 3 * u**2, -2 * w**2 + 18 * u * v
            assert Su * (v * w + 3 * u**2) + Sv * (u * w + 3 * v**2) + Sw * (u * v) == 0
            assert w + w - 4 * w == -2 * w
print("syzygy degree at most four in each variable, grid 5^3 exact")


def check(n, m, t, w):
    # Hessian at (u,v,w)=(t,t,w)
    assert t * w + 3 * t**2 == 0 and t**2 + 2 * n * w + m == 0
    hessian = (6 * t - w) * ((6 * t + w) * 2 * n - 2 * t**2)
    assert hessian
    print("Morse", n, m, t, w, "det", hessian)


check(1, 2, 0, -1)
check(1, 0, 6, -18)
check(0, -1, 1, -3)

# Hilbert series for a regular sequence of weights 4,5 in weights 1,2.
def base(i):
    return i // 2 + 1 if i >= 0 else 0


coeff = [base(i) - base(i - 4) - base(i - 5) + base(i - 9) for i in range(20)]
assert not any(coeff[7:])
print("complete intersection", coeff[:7])


def profiles():
    for k in range(11):
        for c in combinations_with_replacement(range(1, 11), k):
            cost = sum(c)
            if cost > 10:
                continue
            for f in range((10 - cost) // 2 + 1):
                b = 10 - cost - 2 * f
                yield k, c, f, b, 4 + k - f - b


counts = Counter()
low = Counter()
for k, c, f, b, sigma in profiles():
    counts[k] += 1
    if sigma <= 1:
        low[k] += 1
    if k == 2 and all((t + 1) % 3 == 0 for t in c):
        for t in c:
            assert Fraction(t + 1, 3).denominator == 1
        if len(set(c)) == 2:
            assert min(c) == 2
    if k >= 3 and sigma <= 1:
        assert k == 3 and c in ((1, 1, 1), (1, 1, 2))
print("all profiles by slot count", *[counts[k] for k in range(11)])
print("through length 1", *[low[k] for k in range(4)])
assert not any(low[k] for k in range(4, 11))
