#!/usr/bin/env python3
from fractions import Fraction as F
from math import isqrt
import sys
# Invoke with an outward lower decimal for independently certified mode 0.
# These other coefficients are individually padded B40 selective-x lower
# values, not recovered by subtracting one rounded receipt from another.
m0=F(sys.argv[1])
assert m0>=0
higher=sum(map(F,["0.000008827738088640726",
                  "0.0000007285477286824574",
                  "0.00000011991151822793144"]))
pi=F("3.141592653589793") # independently Machin-certified lower
S=10**40
r=F(isqrt(pi.numerator*S*S//pi.denominator),S)
x=4*r*(1+pi*pi/6)+256*pi*r*(m0+higher)
s=10**14
q=x.numerator*s//x.denominator
print(f"combined strict physical lower {q//s}.{q%s:014d}")
