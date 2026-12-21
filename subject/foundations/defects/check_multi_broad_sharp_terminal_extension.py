from fractions import Fraction as F
from math import factorial
import sympy as S
from itertools import combinations
for m in range(1,9):
 old=list(combinations(range(4),2))+[(0,4),(4,1)]
 root=5+m
 ext=[e for j in range(5,root) for e in ((root,j),(j,0))]+[(root,0)]
 ed=old+ext;chi=[-1,-1,1,-1,-1,1,1,1]+[1]*(2*m)+[-1]
 assert len(ed)-root==4+m
 for v in range(root):
  assert S.prod(z for e,z in zip(ed,chi) if v in e)==(-1)**(1+sum(v==e[0] for e in ed))
 if m>=2:
  # log ratios [e/g_last, f/g_last, g_j/g_last], with fixed real q,w.
  k=m-1; A,B=S.symbols('A B',positive=True)
  M=S.zeros(m)
  M[0,0]=A;M[1,0]=-B
  for j in range(m):M[j,k]=-1
  for j in range(k-1):M[j+2,j+1]=1
  assert S.simplify(M.det()**2-(A+B)**2)==0
  M[1,0]=A
  assert M.det()==0
 reduction=F(1)
 for j in range(m,1,-1): reduction/=j
 assert reduction==F(1,factorial(m))
print('all-m physical parity, exact log difference determinants and conductance factorial pass')
