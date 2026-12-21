#!/usr/bin/env python3
"""Gram-free Gaussian moment via independent exact Cartesian-component moments."""
from fractions import Fraction as F
from math import comb,factorial
from functools import lru_cache
def rise(x,j):
 z=F(1)
 for k in range(j):z*=x+k
 return z
def mixture(n,h,s,m):
 return sum(comb(h,j)*rise(F(n,2)+h-j,j)*s**j*(m*m)**(h-j) for j in range(h+1))
@lru_cache(None)
def cart_component(k,s,m):
 # Exact real Gaussian moments with variance s/2.
 return sum(comb(2*k,2*j)*m**(2*k-2*j)*factorial(2*j)*s**j/(4**j*factorial(j)) for j in range(k+1))
def cart_square_power(n,h,s,m):
 a=[F(int(k==0)) for k in range(h+1)]
 for i in range(n):
  b=[cart_component(k,s,m if i==0 else F(0)) for k in range(h+1)]
  a=[sum(comb(k,j)*a[j]*b[k-j] for j in range(k+1)) for k in range(h+1)]
 return a[h]
for n in (3,5,21):
 for s in (F(1),F(2),F(7,3)):
  for m in (F(0),F(1,2),F(3)):
   for h in range(9):
    assert mixture(n,h,s,m)==cart_square_power(n,h,s,m)
assert [comb(4,j)*rise(F(21,2)+4-j,j) for j in range(5)]==[1,54,F(2025,2),F(15525,2),F(326025,16)]
# Gamma-radial shifts checked algebraically on half-integral toy exponents.
for B in (F(13,2),F(17,2),F(12)):
 for r in range(4):
  for a in range(4-r):
   if a:assert rise(B-r-a,a)==(B-r-1)*rise(B-r-a,a-1)
print('243 exact Cartesian Gaussian controls, quartic coefficients, finite Gamma shift checks pass')
