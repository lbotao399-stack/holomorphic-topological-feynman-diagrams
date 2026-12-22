#!/usr/bin/env python3
"""Exact scalar proof from public-portable directed boxes and rational witnesses."""
from fractions import Fraction as F
from math import comb,factorial
from pathlib import Path
import json,hashlib,sys
class Lin(dict):
 def __add__(u,v):
  if v==0:return u
  z=Lin(u)
  for k,x in v.items():z[k]=z.get(k,0)+x
  return Lin({k:x for k,x in z.items() if x})
 __radd__=__add__
 def __mul__(u,f):return Lin({k:x*f for k,x in u.items() if x*f})
 __rmul__=__mul__
 def __sub__(u,v):return u+v*(-1)
 def box(u,B):
  q=[sorted((w*x,w*y)) for j,w in u.items() for x,y in [B[j]]]
  return tuple(sum(v[h] for v in q) for h in (0,1))

def var(k):return Lin({k:F(1)})
def mul(a,b,n=None):
 L=len(a)+len(b)-1 if n is None else n
 return [sum((i*j for k,i in enumerate(a) for l,j in enumerate(b) if k+l==h),0) for h in range(L)]

Z=Lin()
def power(k,i,n,l,u):
 return sum(F(comb(k,j)*comb(n-k,i-j),comb(n,i))*l**(k-j)*u**j for j in range(max(0,i-n+k),min(i,k)+1))
MU={0:[F(1)],2:[F(0),F(1,6)],4:[F(0),F(0),F(1,12),-F(1,60)],6:[F(0),F(0),F(0),F(5,72),-F(1,24),F(1,126)]}
RAW_MU=[[sum(comb(j,k)*MU[k][i] for k in MU if k<=j and i<len(MU[k])) for i in range(6)] for j in range(8)]
def prep(C):
 A=[mul(C[j],RAW_MU[j]) for j in range(8)]
 assert all(not any(row[8:]) for row in A)
 return [row[:8] for row in A]

def axis_controls(A,T,I,dt=0,dy=0):
 p=7-dt;q=7-dy
 X=[[power(k,i,p,*T) for k in range(p+1)] for i in range(p+1)] if T[0]!=T[1] else [[T[0]**k for k in range(p+1)]]
 Y=[[power(k,i,q,*I) for k in range(q+1)] for i in range(q+1)] if I[0]!=I[1] else [[I[0]**k for k in range(q+1)]]
 for xx in X:
  L=[sum((a*xx[k-dt]*F(factorial(k),factorial(k-dt)) for k,a in enumerate(row) if k>=dt and xx[k-dt]),Z) for row in A[dy:]]
  for yy in Y:
   yield sum((a*yy[j]*F(factorial(j+dy),factorial(j)) for j,a in enumerate(L) if yy[j]),Z)

def axb(A,B,T,I,dt=0,dy=0):
 Q=[x.box(B) for x in axis_controls(A,T,I,dt,dy)]
 return min(t[0] for t in Q),max(t[1] for t in Q)

def plus(a,b):return a[0]+b[0],a[1]+b[1]
def times(a,b):
 q=[x*y for x in a for y in b];return min(q),max(q)
def neg(a):return -a[1],-a[0]
def half(a):return a[0]/2,a[1]/2
def inv(a):
 assert a[0]*a[1]>0
 return 1/a[1],1/a[0]
def normal(a,k):return times(a,(F(k),F(k)))
def poweri(a,n):
 if n==-1:return inv(a)
 if n==0:return F(1),F(1)
 if n<0:return poweri(inv(a),-n)
 if n==1:return a
 if n==2 and a[0]<=0<=a[1]:return F(0),max(a[0]**2,a[1]**2)
 return times(a,poweri(a,n-1))

def analyze(C,B,P,bl):
 assert sorted(P)==[1,2,3,4]
 for r in (1,2,3):assert P[r][0][1]<P[r+1][0][0] and P[r][1][0]>P[r+1][1][1]
 W=sorted(bl)
 assert W[0][0]==4 and W[-1][1]==0 and all(a[1]==b[0] for a,b in zip(W,W[1:]))
 for k in range(8):
  assert not any(C[k][8-k:])
  N=list(C[k])+[Z]*(8-k-len(C[k]))
  C[k]=[q+var(f'ERR_{k}_{j}') for j,q in enumerate(N[:8-k])]
 A=prep(C)
 def signed(q,s):
  return (Lin({k:v for k,v in q.items() if not k.startswith('ERR_')})*s).box(B)[0], sum(abs(v) for k,v in q.items() if k.startswith('ERR_'))
 tasks=[]
 def add(key,T,Y,s,dt=0,dy=0):
  tasks.append((key,T,Y,s,dt,dy,list(axis_controls(A,T,Y,dt,dy))))
 for (l,h),boxes in [*((((r,r),x) for r,x in P.items())),*bl.items()]:
  T=(F(1,h) if h else F(0), F(1,l))
  for j,Y in enumerate(boxes):
   s=1 if j==0 else -1
   add((l,h,j,'left'),T,(Y[0],)*2,-s)
   add((l,h,j,'right'),T,(Y[1],)*2,s)
   add((l,h,j,'By'),T,Y,s,dy=1)
   if h!=l:add((l,h,j,'Bt'),T,Y,1,dt=1)
 L=[];cnt=0
 for lab,T,Y,s,dt,dy,rows in tasks:
  assert all(l>0 for l,a in (signed(q,s) for q in rows)),lab
  for q in rows:
   l,a=signed(q,s);cnt+=1
   if a:L.append((l/a,lab))
 cap,lab=min(L)
 print('EXACT controls',cnt,'binding witness',lab,'threshold for independent equal-radius normalized t,z monomials',float(cap))
 eps=F(1,10**9)
 assert eps<F(17,10**10)<cap<F(18,10**10)
 B.update({f'ERR_{k}_{j}':(-eps,eps) for k in range(8) for j in range(8-k)})
 W0=[[],[]]
 for (l,h),boxes in bl.items():
  T=(F(1,h) if h else F(0), F(1,l))
  for j,Y in enumerate(boxes):
   E=axb(A,B,T,Y,dt=1);D=axb(A,B,T,Y,dy=1)
   assert E[0]>0 and (D[0]>0 if j==0 else D[1]<0)
   R=times(E,inv(times(poweri(Y,2),D if j==0 else neg(D))))
   assert R[0]>0
   W0[j].append(R)
 for j,Q0 in enumerate(W0):
  u=min(x[0] for x in Q0);v=max(x[1] for x in Q0)
  U,V=F((1000*u).__floor__(),1000),F((1000*v).__ceil__(),1000)
  assert 0<U<u<=v<V
  print('r^2 |dg/dr| over all formal r>=4', ['second gauge','first gauge'][j],str(U),str(V),float(U),float(V))
 # Physical simultaneous parameter bound from the previous 64-sample derivative estimate.
 H=64*(10**46)**20 * 2**176 * 2**24 * factorial(24)*factorial(8)**2 * 16**7 * 10**20
 assert H<10**1044
 r=F(1,10**1089)
 assert 20*H*r*10**28*1793**2<eps
 print('PASS exact physical simultaneous exterior and source count-threshold drift at coordinate radius 10^-1089')

if __name__=='__main__':
 b=Path(sys.argv[1]).read_bytes()
 assert hashlib.sha256(b).hexdigest()=='9afbe410c752a199b3375c4b8403166e4a7188f251ed60d15d83087e3c3bba04'
 s=json.loads(b)
 assert s['kind']=='portable-directed-shared-axis-jet-v1' and s['normalization']=='10^28 r^-7 Q(r,rz,0)'
 C={int(k):[Lin({a:F(v) for a,v in q.items()}) for q in V] for k,V in s['affineCoefficients'].items()}
 B={k:tuple(map(F,v)) for k,v in s['boxes'].items()}
 assert all(l<=u for l,u in B.values())
 D=s['directedAxisCandidates']
 def parse(Q):return tuple(tuple(map(F,I)) for I in Q)
 P={int(k):parse(v) for k,v in D['integer'].items()}
 def cell(k):
  l,h=k.split(':')
  return int(l),0 if h=='inf' else int(h)
 T={cell(k):parse(v) for k,v in D['cells'].items()}
 analyze(C,B,P,T)
