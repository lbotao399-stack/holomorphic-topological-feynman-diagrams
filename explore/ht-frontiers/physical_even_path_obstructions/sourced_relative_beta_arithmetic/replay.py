#!/usr/bin/env python3
from fractions import Fraction as F
from math import isqrt
def div_exact(x,y):
 a,b=x;c,d=y;N=c*c+d*d
 u,v=a*c+b*d,b*c-a*d
 if u%N or v%N:return None
 return u//N,v//N
def val(x,y):
 k=0
 while (z:=div_exact(x,y)) is not None:
  k+=1;x=z
 return k
def prime(p):return p>1 and all(p%i for i in range(2,isqrt(p)+1))
pairs=[(2,1),(3,2),(4,1),(5,2),(6,1),(5,4),(7,2),(6,5),(8,3),(8,5),(9,4),(10,1)]
assert len({a*a+b*b for a,b in pairs})==len(pairs)
for a,b in pairs:assert prime(a*a+b*b) and (a*a+b*b)%4==1
S=[F(b*b,a*a+b*b) for a,b in pairs]
assert all(0<x<1 for x in S) and len(set(S))==len(S)
for i,(a,b) in enumerate(pairs):
 for j,(c,d) in enumerate(pairs):
  for sign in (-1,1):
   nu=val((a,b),(c,sign*d))-val((a,-b),(c,sign*d))
   assert nu==sign*int(i==j)
# Coordinate columns ordered as the nested cut integrals followed by the full amplitude.
n=len(pairs); U=[[int(i==j)-int(i-1==j) for j in range(n+1)] for i in range(n+1)]
V=[[int(j<=i) for j in range(n+1)] for i in range(n+1)]
assert [[sum(a*b for a,b in zip(row,col)) for col in zip(*V)] for row in U]==[[int(i==j) for j in range(n+1)] for i in range(n+1)]
print("12 separated rational cut pin fixtures, the signed prime-valuation matrix, and the exact partition change pass.")
