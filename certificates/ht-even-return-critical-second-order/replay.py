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
 A=prep(C); ZI=(F(29749,8192),F(15827,4096))
 def signcell(I,B0):
  z=Aff.unit('_z',I);P=[Aff(1)]
  for _ in range(16):P.append(P[-1]*z)
  V={k:Aff.unit(k,B0[k]) for k in B0};V['_const']=Aff(1)
  def val(L):
   return sum((v*V[k] for k,v in L.items()),Aff())
  # All derivatives scaled by z^7 (positive). If inserting A7=−Σ_{i<7} A_i z^{i−7},
  # high-root equality exactly, then each derivative remains direct polynomial in z.
  l=sum((-V['A'+str(j)]*P[j] for j in range(7)),Aff())
  def E(d,e):
   q=Aff()
   for j in range(e,8):
    L={k:v for k,v in A[j][d].items() if k!='A7'} if len(A[j])>d else {}
    k=A[j][d].get('A7',0) if len(A[j])>d else 0
    f=F(factorial(d)*factorial(j),factorial(j-e))
    q+=f*(P[7+j-e]*val(L)+k*P[j-e]*l)
   return q
  D=E(0,1);X=E(1,0);Y2=E(0,2);X2=E(2,0)*F(1,2);Z=E(1,1)
  K=X2*D*D-X*Z*D+(X*X)*Y2*F(1,2)
  Kf=K+X*(z*Y2)*D*F(1,6)
  return Kf.box(),K.box(),D.box()
 out=[];queue=[(ZI,B,0)];count=0
 while queue:
  assert count<2000
  I,BB,k=queue.pop()
  a,b,D=signcell(I,BB);count+=1
  if a[0]>0 and b[1]<0 and D[1]<0:
   den=poweri(neg(D),3)
   out.append((times(a,inv(den)),times(b,inv(den)),k,a[0],b[1]))
   continue
  assert k<15 and not (a[1]<0 or b[0]>0),(I,k)
  if k%3!=2:
   m=sum(I)/2
   queue.extend([((I[0],m),BB,k+1),((m,I[1]),BB,k+1)])
  else:
   LL,UU=BB['A6'];m=(LL+UU)/2
   queue.extend([(I,dict(BB,A6=(LL,m)),k+1),(I,dict(BB,A6=(m,UU)),k+1)])
 assert out and count==2*len(out)-1
 assert max(x[1][1] for x in out)<0<min(x[0][0] for x in out)
 print('PASS certified full centered affine cover, total/leaves/depth',count,len(out),max(x[2] for x in out))
 print('signed scaled numerator extrema',float(min(x[3] for x in out)),float(max(x[4] for x in out)))
 for idx,name in enumerate(['fixed critical gauge','straight critical window equality']):
  l=min(x[idx][0] for x in out);u=max(x[idx][1] for x in out)
  W=(F((1000*l).__floor__(),1000),F((1000*u).__ceil__(),1000))
  assert W[0]<l<=u<W[1]
  print('second correction',name,'exact thousandth bounds',*[str(v) for v in W], 'decimal',*[float(v) for v in W])

p=json.loads(Path(sys.argv[1]).read_text())
C=[[{k:F(v) for k,v in r.items()} for r in a] for a in p['rows']]
B={k:tuple(map(F,r)) for k,r in p['outwardPrimitiveIntervals'].items()}
analyze(C,B)
