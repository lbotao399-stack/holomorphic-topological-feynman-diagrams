#!/usr/bin/env python3
"""Exact elementary controls for the hard side-triangle finite part."""
from math import comb
from fractions import Fraction as F
from odd_three_point import _two_sides

# For b≥0, the ignored v<δ corner has O(δ^(b+2)) mass, no constant.
# Integrate the exact polynomial ∫_{1-u}^1 v^b dv and then each u power.
def hard_polynomial(a,b):
    return sum(F((-1)**(k-1)*comb(b,k-1),k*(a+k+1))
               for k in range(1,b+2) if a+k+1)
for a in range(-15,8):
    for b in range(10):
        z=(hard_polynomial(a,b),F(0))
        assert _two_sides(a,b)==_two_sides(b,a)==z,(a,b,z)
# Both-negative controls:
# (-1,-1): integrate -log(1-u)/u and let δ→0, gives ζ(2).
# (-2,-2): middle δ...1-δ integral 2 log((1-δ)/δ);
# its last strip contributes exactly 1, hence the hard constant 1.
assert _two_sides(-1,-1)==(F(0),F(1,6))
assert _two_sides(-2,-2)==(F(1),F(0))
# Diagonal analytic mismatch for (-3,1), from the -z/2 coefficient
# of u² in ∫_{1-u}^1 v^(1+z) dv and the accompanying z^-1 pole.
assert _two_sides(-3,1)==(F(-1),F(0))
assert hard_polynomial(-3,1)-F(1,2)==F(-3,2)
print("hard Mellin regulator: 230 exact elementary controls and two both-negative cases pass")
