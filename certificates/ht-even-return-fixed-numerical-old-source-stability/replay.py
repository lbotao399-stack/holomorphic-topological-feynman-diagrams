#!/usr/bin/env python3
"""Tiny exact source/width mismatch replay, no graph period integration."""
import json,re,hashlib,sys
from fractions import Fraction as F
from pathlib import Path
data=Path(__file__).with_name('incidence.json').read_bytes()
assert hashlib.sha256(data).hexdigest()=='3bf487d04d50c742a906718241043c047279e4aff8e6e86404f86e84588a2072'
q=json.loads(data)
E=list(map(tuple,q['edges']));I=set(q['I'])
C=list(map(tuple,zip(*q['C'])));n=8
e=E.index((0,4)); act=[E.index(v) for v in [(0,8),(1,2),(2,3),(5,6)]]; dist=E.index((3,4))
assert (e,dist)==(0,16)
A={0,1,2,3,8,9}
flow=[int(u in A)-int(v in A) for u,v in E]
base=[F(1000 if j in I or j==dist else 1) for j in range(len(E))]
jc=[F(v,1)/t for v,t in zip(flow,base)]
def solve(A,v):
 M=[[F(z) for z in row]+[F(x)] for row,x in zip(A,v)]
 for k in range(len(v)):
  p=next(i for i in range(k,len(v)) if M[i][k]);M[k],M[p]=M[p],M[k]
  p=M[k][k];M[k]=[z/p for z in M[k]]
  for i in range(len(v)):
   if i!=k:
    p=M[i][k];M[i]=[a-p*b for a,b in zip(M[i],M[k])]
 return tuple(row[-1] for row in M)
def dot(u,v):return sum(a*b for a,b in zip(u,v,strict=True))
def verify(m):
 xi=F(9,5);inv_g=F(11,7);c=F(13,4)
 g=[F(3+j,2+j) for j in range(m)];t=[F(8+j,3+2*j) for j in range(m)]
 a=[1/(x+y) for x,y in zip(g,t)];s=sum(a);b=c/(1+c*s)
 old=base.copy()
 for j,v in zip(act,[F(11,8),F(3,4),F(9,7),F(12,5)]):old[j]=v
 old[e]=c
 var_cross=E.index((0,6));old[var_cross]+=F(1,11)
 old[E.index((1,9))]+=F(1,13)
 delta=[F(0)]*len(E)
 delta[act[1]]=F(2,7);delta[E.index((1,5))]=F(-1,13);delta[E.index((8,9))]=F(1,29)
 U=tuple(sum(C[j][k]*(old[j]*delta[j]+(old[j]-base[j])*jc[j]) for j in range(len(E)) if j!=e) for k in range(n))
 jref=[jc[j]+delta[j] for j in range(len(E))];jref[e]=xi
 U0=tuple([0]*m)
 D=[]
 for j,col in enumerate(C):D.append(col+(tuple([-1]*m) if j==e else U0))
 for i in range(m):
  new=tuple(int(i==k) for k in range(m));D.extend([(0,)*n+new,(0,)*n+new])
 L=old+[v for i in range(m) for v in (g[i],t[i])]
 assert len(L)==len(D)
 jref+= [v for i in range(m) for v in (inv_g,F(0))]
 M=[[sum(x*d[i]*d[j] for x,d in zip(L,D)) for j in range(n+m)] for i in range(n+m)]
 S=tuple(sum(v*x*d[i] for v,x,d in zip(jref,L,D)) for i in range(n+m))
 # CTjref minus nominal exactly U in old rows and zero in new rows.
 N=tuple((c*xi-1)*z for z in C[e])+tuple(-c*xi+x*inv_g for x in g)
 assert tuple(x-y for x,y in zip(S,N))==U+U0
 true=solve(M,S)
 true=[j-dot(d,true) for j,d in zip(jref,D)]
 old[e]=b
 B=[[sum(x*d[i]*d[j] for x,d in zip(old,C)) for j in range(n)] for i in range(n)]
 z=solve(B,U)
 assert solve(M,U+U0)==z+tuple(b*x*dot(C[e],z) for x in a)
 LAM=xi+inv_g*sum(x*y for x,y in zip(a,g))
 ec=solve(B,C[e]);J=dot(C[e],ec);Q=1-b*J
 pred=[(b/c)*(LAM*Q+J-dot(C[e],z)) if j==e
     else jc[j]+delta[j]+(1-b*LAM)*dot(d,ec)-dot(d,z) for j,d in enumerate(C)]
 assert pred==true[:len(E)]
 # Each added degree-two vertex's signed midpoint reference column is protected.
 for i in range(m):assert true[len(E)+2*i]-true[len(E)+2*i+1]==inv_g
 print('PASS full positive block and return factor',m,'active-source current',pred[act[1]],'raw mismatch U',U)
for m in (2,4):verify(m)
# The old deletion (no return) is connected, hence every zero-sum old charge has
# a reference on a fixed old spanning tree omitting e.
nodes=set().union(*(set(x) for x in E));reached={0}
for _ in range(len(nodes)):
 for i,(u,v) in enumerate(E):
  if i!=e and (u in reached or v in reached):reached.update((u,v))
assert reached==nodes==set(range(10))
print('PASS old deletion connected; arbitrary 9D old zero-sum perturbations admit return-free representative')
# Uniform symbolic overestimate for all 64 interpolation samples and 20 parameters.
from math import factorial
ind=4+1
assert len(E)-ind-1==11
box_floor=F(1,2); L=(len(E)-ind)*1001+ind
D8=factorial(8)*L**8; A7=64*factorial(7)*L**7
# All 11 exterior first derivatives in the raw coefficient norm: monomial
# derivative ≤16 on held positive widths. Nine tree injection directions have
# reference current coefficients 0, ±1; U has norm ≤2L, derivative ≤2L.
assert (16*(10*D8+10*A7+2*L*A7)+D8+2*L*A7)<10**46
M=10**46
H=64*M**20 * 2**176 * 2**24 * factorial(24)*factorial(8)**2 * 16**7 * 10**20
assert H<10**1100
assert 20*F(1,10**1160)*H*10**28*1793**2<F(1,10**6)
print('PASS conservative combined fixed-numeric exterior+source radius 10^-1160; individual sample derivative H digits',len(str(H)))
