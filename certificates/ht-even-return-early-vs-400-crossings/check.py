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
assert all(len(c)<=8-k for k,c in C.items())
def v(t,h,y):
 return sum((q*(t**i*h**j*y**k) for (i,j,k),q in H.items()),Lin())
def axis(tbox,y):
 S={}
 for (i,j,k),q in H.items():
  S[i]=S.get(i,Lin())+q*(y**(j+k))
 n=max(S)
 out=[sum((q*powB(i,n,l,*tbox) for i,q in S.items()),Lin()).box(B) for l in range(n+1)]
 return out
x=F(39,10); tau=F(1,400)
V=axis((0,tau),x)
m=max(u for _,u in V)
print('uniform high axis maximum at y=39/10',str(m),float(m))
if m>=0:
 for i,I in enumerate(V):
  if I[1]>=0:print('first nonnegative control',i,len(V)-1,*map(str,I));break
 raise SystemExit('unsplit high box unresolved; endpoint not yet certified')
R=[]
for r in range(1,40):
 a,b=v(F(1,r),F(2)+F(512,r),F(2)).box(B)
 if b>=0:
  print('first early endpoint not certified',r,str(a),str(b));raise SystemExit(1)
 R.append((b,r))
u,r=max(R)
print('all 39 early upper witnesses xi=512,y=2 negative; worst',r,str(u),float(u))
assert F(400)*(F('3.63151')-F(2,25)-2)>512
print('PASS both endpoint gates')
