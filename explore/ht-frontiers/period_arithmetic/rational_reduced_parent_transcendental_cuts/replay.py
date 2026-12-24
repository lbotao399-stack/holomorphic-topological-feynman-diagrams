#!/usr/bin/env python3
"""Exact rational factors only; canonical kernel normalization checked in parent source packet."""
from fractions import Fraction as F
# Gamma half factors below omit their common sqrt(pi).
assert F(1,2)*(F(1,2)**2/F(2))/F(15,8)==F(1,30)
# x=g1/(g1+g2) <= 1/5 iff 4*g1 <= g2 iff T1 >= 4*T2.
tan=F(1,2)
s2=2*tan/(1+tan*tan)
c2=(1-tan*tan)/(1+tan*tan)
assert (1-c2)/2==F(1,5) and s2*s2+c2*c2==1
assert (2*s2*c2)/2==F(12,25)
# B(3/2,3/2) = pi/8; with x=sin²(phi), measure is (1-cos4phi)/4.
assert F(1,4)/F(1,8)==2
assert F(1,16)/F(1,8)*(2*s2*c2)==F(12,25)
print('parent/pi = 1/30; beta cutoff = 1/5; exact sine term = 12/25')
