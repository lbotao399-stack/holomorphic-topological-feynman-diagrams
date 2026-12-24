#!/usr/bin/env python3
"""Six-HPL universal unit symbol and ordered Lie certificate for real mark λ."""
from collections import Counter
from itertools import product
Q={'00011':8,'00101':4,'00110':4,'01001':-4,'01010':-4,'01100':-8}
def subst(w,A):
 out={'':1}
 for a in w:
  z=Counter()
  for x,c in out.items():
   for y,d in A[a].items():z[x+y]+=c*d
  out=z
 return out
T=Counter()
# C=-2G, and the outer-to-inner HPL order is the order of the unit cuts.
for w,c in Q.items():
 for M in ({'0':{'V':-1},'1':{'V':1,'U':-1}},
           {'0':{'U':1,'V':-1},'1':{'V':1}}):
  for s,d in subst(w,M).items():T[s]+=-4*c*d
T={w:c for w,c in T.items() if c}
assert T=={'UUUVV':-32,'UUVUV':-16,'UUVVU':-16,'UUVVV':64,
 'UVUUV':16,'UVUVU':16,'UVVUU':32,'UVVUV':-32,'UVVVU':-32}
def comm(A,B):
 R=Counter()
 for x,c in A.items():
  for y,d in B.items():R[x+y]+=c*d;R[y+x]-=c*d
 return R
U={'U':1};V={'V':1}
L=comm(U,comm(U,comm(comm(U,V),V)))
assert sum(c*T.get(w,0) for w,c in L.items())==48
print('Full universal tensor',T)
print('C Lie projection',48,'physical G',-24,'log2 and log(A−1) absent')
