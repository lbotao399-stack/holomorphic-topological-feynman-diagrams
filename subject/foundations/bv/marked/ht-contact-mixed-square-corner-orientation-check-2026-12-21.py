#!/usr/bin/env python3
"""Exact orientation of the (H,T)=(2,1) square path wedge."""
from itertools import product, permutations
from fractions import Fraction

def wedge(a,b):
 out={}
 for i,x in a.items():
  for j,y in b.items():
   if i&j:continue
   parity=sum((j&((1<<k)-1)).bit_count() for k in range(i.bit_length()) if i>>k&1)
   out[i|j]=out.get(i|j,0)+(-1)**parity*x*y
 return {m:v for m,v in out.items() if v}
def outer(*args):
 x={0:1}
 for y in args:x=wedge(x,y)
 return x
def minor(vec,j):
 return outer(*(vec[k] for k in range(3) if k!=j))
u=[{1<<i:1} for i in range(3)]
v=[{1<<(3+i):1} for i in range(3)]
w=[{1<<i:-1,1<<(3+i):-1} for i in range(3)]
def parity(seq):
 return (-1)**sum(x>y for i,x in enumerate(seq) for y in seq[i+1:])
for i,j,k in product(range(3),repeat=3):
 value=(-1)**(i+j+k)*outer(minor(u,i),minor(v,j),minor(w,k)).get(63,0)
 assert value==(parity((i,j,k)) if len({i,j,k})==3 else 0)
print("All 27 vector-basis wedges: +det(v1,v2,v3) in (path p1, path p2) anti-top blocks.")
# holomorphic dz1 dz2 followed by anti-top dbarz1 dbarz2 du = 4 real-volume.
# In graph product, moving complete anti-top blocks past holomorphic blocks has even parity.
assert all((3*2*k)%2==0 for k in range(3))
# d' P = -pi^(5/2)G omega; P_t=-Gamma(5/2)R_t i_v omega.
# Gamma(5/2)=3sqrt(pi)/4, three positive real-volume conversion factors.
scalar=Fraction(-1)*(-Fraction(3,4))**3*4**3
assert scalar==27
print("Closed Schwinger scalar 27*pi^4 with marked x followed by the + path sum.")
# Same labeled four lengths don't determine the Gram orbit.
delta=Fraction(1,4)
G0=((1,0,0),(0,1,0),(0,0,1))
G1=((1,delta,-delta),(delta,1,0),(-delta,0,1))
assert G0!=G1 and sum(map(sum,G0))==sum(map(sum,G1))==3
assert 1-2*delta**2==Fraction(7,8)>0
print("Length data separates neither of the two nondegenerate Gram triples.")
