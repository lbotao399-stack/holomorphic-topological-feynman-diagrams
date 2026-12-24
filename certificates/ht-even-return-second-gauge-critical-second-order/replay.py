from collections import defaultdict
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json, sys
def plus(a,b):return (a[0]+b[0],a[1]+b[1])
def times(a,b):
 q=[u*v for u in a for v in b];return min(q),max(q)
def inv(a):
 assert a[0]*a[1]>0
 return 1/a[1],1/a[0]
def neg(a):return -a[1],-a[0]
def normal(a,k):return times(a,(F(k),F(k)))
def poweri(a,n):
 assert n==3 and a[0]>0
 return a[0]**3,a[1]**3
def prep(C):
 # Raw moments through t², from the centered μ₂ and μ₄.
 A=[]
 for j,L in enumerate(C):
  raw=[F(1),F(comb(j,2),6),F(comb(j,4),12)]
  res=[defaultdict(F) for _ in range(3)]
  for k in range(3):
   for n,q in enumerate(L[:k+1]):
    for key,v in q.items():res[k][key]+=v*raw[k-n]
  A.append(res)
 return A
ZERO=(F(0),F(0))
def wide(a):return max(map(abs,a))
class Aff:
 def __init__(self,c=0,v=None,r=ZERO):
  self.c=F(c);self.v={} if v is None else v;self.r=r
 @staticmethod
 def unit(k,I):
  lo,hi=I;return Aff((lo+hi)/2,{k:(hi-lo)/2})
 def rad(self):return sum(map(abs,self.v.values()))
 def err(self):a=self.rad();return plus((-a,a),self.r)
 def box(self):return plus((self.c,self.c),self.err())
 def __add__(self,q):
  if not isinstance(q,Aff):q=Aff(q)
  V=defaultdict(F,self.v)
  for k,u in q.v.items():V[k]+=u
  return Aff(self.c+q.c,dict(V),plus(self.r,q.r))
 __radd__=__add__
 def __neg__(self):return self*(-1)
 def __sub__(self,q):return self+(-q)
 def __mul__(self,q):
  if not isinstance(q,Aff):return Aff(q*self.c,{k:q*u for k,u in self.v.items()},normal(self.r,q))
  V=defaultdict(F,{k:q.c*v for k,v in self.v.items()})
  for k,u in q.v.items():V[k]+=self.c*u
  return Aff(self.c*q.c,dict(V),plus(plus(normal(self.r,q.c),normal(q.r,self.c)),times(self.err(),q.err())))
 __rmul__=__mul__

def analyze(C,B):
 A=prep(C); ZI=(F(637,163840),F(649,163840))
 def signcell(I,B0):
  z=Aff.unit('_z',I);P=[Aff(1)]
  for _ in range(16):P.append(P[-1]*z)
  V={k:Aff.unit(k,B0[k]) for k in B0};V['_const']=Aff(1)
  def val(L):
   return sum((v*V[k] for k,v in L.items()),Aff())
  # Eliminate A0 = −Σ_{j>=1} A_j z^j at the exact low root; no scaling needed.
  l=sum((-V['A'+str(j)]*P[j] for j in range(1,8)),Aff())
  def E(d,e):
   q=Aff()
   for j in range(e,8):
    L={k:v for k,v in A[j][d].items() if k!='A0'} if len(A[j])>d else {}
    k=A[j][d].get('A0',0) if len(A[j])>d else 0
    f=F(factorial(d)*factorial(j),factorial(j-e))
    q+=f*(P[j-e]*val(L)+k*P[j-e]*l)
   return q
  D=E(0,1);X=E(1,0);Y2=E(0,2);X2=E(2,0)*F(1,2);Z=E(1,1)
  K=X2*D*D-X*Z*D+(X*X)*Y2*F(1,2)
  Kf=K+X*(z*Y2)*D*F(1,6)
  return Kf.box(),K.box(),D.box(),(X*X*D+z*K).box()
 out=[];queue=[(ZI,B,0)];count=0
 while queue:
  assert count<1200
  I,BB,k=queue.pop()
  a,b,D,G=signcell(I,BB);count+=1
  if all(u<0 or l>0 for l,u in (a,b,G)) and D[0]>0:
   den=poweri(D,3)
   out.append((times(neg(a),inv(den)),times(neg(b),inv(den)),times(G,inv(times(den,poweri(I,3))))));continue
  assert k<8,(I,k)
  m=sum(I)/2
  queue.extend([((I[0],m),BB,k+1),((m,I[1]),BB,k+1)])
 assert len(out)==2 and count==2*len(out)-1
 assert min(x[0][0] for x in out)>0 and min(x[1][0] for x in out)>0 and max(x[2][1] for x in out)<0
 print('complete centered affine cover, total/leaves',count,len(out))
 for idx,name in enumerate(['fixed limiting second gauge','straight critical window correction','second gauge coefficient']):
  l=min(x[idx][0] for x in out);u=max(x[idx][1] for x in out)
  W=(F((10**8*l).__floor__(),10**8),F((10**8*u).__ceil__(),10**8))
  assert W[0]<l<=u<W[1]
  print(name,'exact outward',*[str(v) for v in W], 'decimal',*[float(v) for v in W],flush=True)

p=json.loads(Path(sys.argv[1]).read_text())
C=[[{k:F(v) for k,v in r.items()} for r in a] for a in p['rows']]
B={k:tuple(map(F,r)) for k,r in p['outwardPrimitiveIntervals'].items()}
analyze(C,B)
