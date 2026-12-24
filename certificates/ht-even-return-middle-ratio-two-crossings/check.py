#!/usr/bin/env python3
"""Portable scalar-only onset proof: no installed project, paths, old tensors or quadrature."""
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import factorial,comb
from pathlib import Path
assert __debug__
BASE=Path(__file__).resolve().parent
class Lin(dict):
 def __add__(self,q):
  if q==0:return self
  L=Lin(self)
  for k,v in q.items():L[k]=L.get(k,0)+v
  return Lin({k:v for k,v in L.items() if v})
 __radd__=__add__
 def __mul__(self,c):return Lin({k:v*c for k,v in self.items() if v*c})
 __rmul__=__mul__
 def box(self,B):
  z=[sorted((v*B[k][0],v*B[k][1])) for k,v in self.items()]
  return sum(q[0] for q in z),sum(q[1] for q in z)
def mul(a,b):
 return [sum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i+j==k) for k in range(len(a)+len(b)-1)]
def powB(k,n,i,L,U):
 return sum(F(comb(k,j)*comb(n-k,i-j),comb(n,i))*L**(k-j)*U**j for j in range(max(0,i-n+k),min(i,k)+1))
MU={0:[F(1)],2:[F(0),F(1,6)],4:[F(0),F(0),F(1,12),-F(1,60)],6:[F(0),F(0),F(0),F(5,72),-F(1,24),F(1,126)]}
a=(BASE/'affine_inputs.json').read_bytes()
assert sha256(a).hexdigest()=='02822b98d1db0d10f38b2fb90013332943bc82a1099b000534e529a751d43bef'
j=json.loads(a)
assert (j['tag'],j['degree'],j['normalization'])==('physical-even-path-aligned-affine-primitive-box',7,'10^28 r^-7 Q(r,rz,0)')
B={k:tuple(map(F,lr)) for k,lr in j['variables'].items()}
C={k:[Lin({v:F(c) for v,c in z.items()}) for z in L] for k,L in enumerate(j['polys'])}
assert len(C)==8 and all(len(v)<=8-k for k,v in C.items())
assert all(l<=r for l,r in B.values())
assert set(B)=={k for L in C.values() for q in L for k in q}
from math import prod
H={}
for k in range(8):
 for j in MU:
  if j<=k:
   for i,q in enumerate(mul(C[k],MU[j])):
    H[i,k-j,j]=H.get((i,k-j,j),Lin())+q*comb(k,j)
def evalh(t,h,y):
 S={}
 for (i,j,k),q in H.items():S[i]=S.get(i,Lin())+q*(h**j*y**k)
 n=max(S)
 vals=[sum((q*powB(i,n,l,*t) for i,q in S.items()),Lin()).box(B) for l in range(n+1)]
 return min(x[0] for x in vals),max(x[1] for x in vals)
T=(F(1,399),F(1,40))
for h,y in [(F(1,200),F(0)),(F(5),F(2))]:
 l,u=evalh(T,h,y)
 print('moderate pure/left gate',h,y,str(l),str(u),float(l),float(u))
 if y:assert u<0
 else:assert l>0
# Divide exactly by t after root substitution in H(t,z+10t,z+8t).
S={};Z=Lin()
for (i,h,k),q in H.items():
 for a in range(h+1):
  for b in range(k+1):
   t=i+a+b; p=h+k-a-b; f=comb(h,a)*comb(k,b)*10**a*8**b
   S[t,p+7]=S.get((t,p+7),Z)+Lin({k:v*f for k,v in q.items() if k!='A7'})
   c=-q.get('A7',0)*f
   if c:
    for l in range(7):S[t,p+l]=S.get((t,p+l),Z)+Lin({'A'+str(l):c})
assert not any(q for (t,j),q in S.items() if t==0)
S={(t-1,j):q for (t,j),q in S.items() if t}
a,b=F('3.63151'),F('3.86287')
nt=max(t for t,j in S);nz=max(j for t,j in S)
M=None
for d in range(32):
 I=(a+F(d,32)*(b-a),a+F(d+1,32)*(b-a))
 P=[[powB(t,nt,l,*T) for t in range(nt+1)] for l in range(nt+1)]
 Q=[[powB(j,nz,k,*I) for j in range(nz+1)] for k in range(nz+1)]
 for p in P:
  V={}
  for (t,j),q in S.items():
   if p[t]:V[j]=V.get(j,Z)+q*p[t]
  for u in Q:
   lo,hi=sum((x*u[j] for j,x in V.items() if u[j]),Z).box(B)
   M=lo if M is None else min(M,lo)
print('moderate shifted bound scaled lower',str(M),float(M))
assert M>0

# Extend slope comparison to s>=2r: H_y<=0 throughout the prior high implicit chart.
HY={(i,j,k-1):q*k for (i,j,k),q in H.items() if k>0}
def tensor_signed_hi(S,*boxes):
 dims=[]
 for ax,I in enumerate(boxes):
  T={};n=max(key[ax] for key in S);dims.append(n+1)
  for key,q in S.items():
   for j in range(n+1):
    v=powB(key[ax],n,j,*I)
    if v:
     kk=(*key[:ax],j,*key[ax+1:]);T[kk]=T.get(kk,Z)+q*v
  S=T
 from itertools import product
 return max(S.get(k,Z).box(B)[1] for k in product(*(range(n) for n in dims)))
hy=tensor_signed_hi(HY,(0,F(1,400)),(F('3.63151')-F(2,25),F('3.86287')+F(2,25)),(F(2),F(5)))
assert hy<=0
print('exact H_y upper on high implicit chart',str(hy))
assert F(2)*(F('3.63151')-F(2,25)-2)>3
assert F('3.86287')+F(8,40)<5
print('PASS 40<=r<=399, s>=max(400,2r)')
