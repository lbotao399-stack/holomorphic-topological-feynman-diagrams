

from itertools import combinations
from collections import defaultdict
from fractions import Fraction as F
from math import prod
E=[(0,1),(1,2),(2,3),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(3,4)]
lam=[2000,2000,1000,1001,-1001,-2000,-2000,-1000]
N=len(E); full=(1<<N)-1
def bit(M):
 while M:
  m=M&-M;yield m.bit_length()-1;M^=m
def rank(M):
 p=list(range(8))
 def rt(i):
  while p[i]!=i:i=p[i]
  return i
 n=0
 for i in bit(M):
  a,b=map(rt,E[i])
  if a!=b:p[a]=b;n+=1
 return n
rk=[rank(m) for m in range(1<<N)]

cyc=[0]*(1<<N)
for P in range(1,full):
 cyc[P]=sum(1<<e for e in bit(P) if rk[P^(1<<e)]==rk[P])
ports=[(1,6,4),(1,6,3)];leaves=[(0,7),(2,5)]
witness=[]
for side in range(2):
 W=[]
 for l in leaves[side]:
  J=[1<<E.index(tuple(sorted((p,l)))) for p in ports[side]]
  for k in range(3):W.append((l,k,sum(J)-J[k],J[k]))
 witness.append(W)
def diffw(P):
 return [(l,k,ll,kk) for l,k,S,T in witness[0] if P&S==S and not P&T for ll,kk,SS,TT in witness[1] if k!=kk and P&SS==SS and not P&TT]

from fractions import Fraction as F
from collections import Counter
T=defaultdict(set)
for P in range(1,full):
 d=max(2,3*rk[P]-P.bit_count()-rk[cyc[P]])
 if any(P&S==S and not(P&T0) for B in witness for l,k,S,T0 in B):
  T[(P.bit_count(),1)].add(d)
 if diffw(P):
  assert d>=3
  T[(P.bit_count(),2)].add(d)
maxmult=[]
for k in range(1,13):
 d1=min(T[(k,1)],default=0);d2=min(T[(k,2)],default=0)
 r1=F(2*d1,2*d1-3) if d1 else F(1)
 r2=F(max(4,d2),max(4,d2)-3) if d2 else F(1)
 maxmult.append(max(r1,r2))
 print(k,d1,d2,r1,r2,max(r1,r2))
print('product',prod(maxmult),float(prod(maxmult)))

crit=defaultdict(int)
for P in range(1,full):
 if diffw(P):
  d=3*rk[P]-P.bit_count()-rk[cyc[P]]
  assert d>=3
  if d==3:crit[P.bit_count()]+=1
assert crit=={7:16,9:8,11:24}
D=prod(maxmult);assert D==F(4194304,15)
from math import factorial
for k in (14,16,18,20):
 y=F(7*k,2)
 v=24*1184000000000*D*3*F(1,10**(3*k//2))*(1+y+y*y/2)
 print(k,float(v))
 if k==16:assert v<F(39,1000)
 if k==18:assert v<F(49,10**6)
 if k==20:assert v<F(61,10**9)

