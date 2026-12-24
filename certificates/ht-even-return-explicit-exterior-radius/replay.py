#!/usr/bin/env python3
"""Scalar rank/accounting replay only: never executes the provided source evaluator."""
import hashlib,json,math,re,sys
from fractions import Fraction as Q
from pathlib import Path
x=json.loads(Path(sys.argv[1]).read_text());E=list(map(tuple,x['edges']));C=x['C']
assert max(abs(z) for row in C for z in row)<=1
active=[(0,8),(1,2),(2,3),(5,6),(0,4)]
side={0,1,2,3,8,9};I={e for e in E if (e[0] in side)==(e[1] in side)}
assert list(map(E.index,sorted(I)))==x['I']
held_internal=sorted(I-set(active))
assert held_internal==[(1,9),(4,7),(6,7),(8,9)]
fixed=[e for e in E if e not in active]
def rank(es):
 A=[[Q(row[E.index(e)]) for e in es] for row in C]
 k=0
 for j in range(len(es)):
  p=next((i for i in range(k,len(A)) if A[i][j]),None)
  if p is None:continue
  A[k],A[p]=A[p],A[k];p=A[k][j];A[k]=[a/p for a in A[k]]
  for i in range(k+1,len(A)):
   p=A[i][j];A[i]=[a-p*b for a,b in zip(A[i],A[k])]
  k+=1
 return k
assert rank(active)==5 and rank(fixed)==8 and len(E)==17
assert [x['held_fixture_widths'][E.index(e)] for e in held_internal]==[1000]*4
assert max(x['held_fixture_widths'])<=1000 and min(x['held_fixture_widths'])>=1
L=len(fixed)*1001+len(active)
assert L<2*10**4
fact=math.factorial
det=fact(8)*L**8
adj=64*fact(7)*L**7
# Either a single determinant/contraction, return (Lambda*a+d) or (1−b Lambda)*adj.
M=10*max(det,adj)
assert 8*M<10**43 and M>1
S=2**24*fact(24)*fact(8)**2 * 16**7
# Same stripped raw kernel as published. 10^20 also covers the isolated fixed
# scale sqrt(1000), W-coordinate conversion 1000^4 etc if left outside.
H=42*M**20*S*10**20
eps=Q(1,10**880)
row_sum=sum(Q(fact(9),(j+1)*fact(j-1)*fact(8-j)) for j in range(1,9))
assert row_sum==1793
actual=4*eps*H*row_sum**2*10**28
assert H<10**836 and actual<Q(1,10**6)
print('PASS raw exact ranks',rank(active),rank(fixed),'held internal',held_internal)
print('PASS coefficient and derivative budget L, M digits, sample Lipschitz H digits',L,len(str(M)),len(str(H)))
print('PASS 4 × H × 10^-880 × 1793² × 10^28 < 10^-6; no integration or raw evaluation')
