"""Replay the uniqueness subfamily of the fractional-spoke sector."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import prod

from check import DUAL, converges, nullities, rank_two
from halfq import gamma
from odd_three_point import _position_integral

q = F(5, 2)
dual_n = nullities(DUAL)


def unique_spoke_period(alpha, spoke, pole=q):
    assert spoke < 6 and F(alpha[spoke]).denominator == 2
    assert converges(alpha, pole, dual_n)
    beta = tuple(pole-x for x in alpha)
    stars = (beta[:3], beta[3:6])
    removed, remaining = stars[spoke//3], stars[1-spoke//3]
    assert sum(removed) == 2*pole
    opposite = tuple(pole-x for x in removed)
    direct = tuple(x+y for x,y in zip(beta[6:], reversed(opposite)))
    prefactor = (prod(gamma(x)[0] for x in beta[6:] + opposite)
                 / prod(gamma(x)[0] for x in direct))
    return tuple(prefactor*x for x in _position_integral((remaining,), direct, pole))


def main():
    witnesses = ((F(1,2), 1, 1, 1, 1, 2, 2, 2, 2),
                 (F(1,2), 1, 1, 2, 1, 1, 2, 2, 2))
    rows = tuple(unique_spoke_period(a, 0) for a in witnesses)
    # Hand derivation: moments -1/8 + 3*zeta(2)/16 and 3/4 - 3*zeta(2)/8.
    assert rows == ((F(-8,3), F(2,3)), (F(16), F(-4,3)))
    assert rank_two(rows) == F(-64,9)
    counts = Counter()
    values = Counter()
    for e in range(6):
        for h in (F(1,2), F(3,2)):
            for others in product((1,2), repeat=8):
                a = others[:e] + (h,) + others[e:]
                k = 3*(e//3)
                if sum(a[k:k+3]) != q or not converges(a,q,dual_n):
                    continue
                counts[e] += 1
                values[unique_spoke_period(a,e)] += 1
    assert counts == Counter({e:3 for e in range(6)})
    assert values == Counter({rows[0]:12, rows[1]:6})
    print("mixed-star uniqueness: 18 labeled inputs, 3 per spoke")
    print("coefficient channels:", sorted(values.items()))
    print("sharp determinant:", rank_two(rows))


if __name__ == "__main__":
    main()
