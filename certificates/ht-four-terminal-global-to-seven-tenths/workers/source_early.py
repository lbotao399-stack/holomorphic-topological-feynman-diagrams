import sys,json
from hashlib import sha256
from pathlib import Path
import sympy as s
import numpy as np
from fractions import Fraction as F
from math import comb,lcm
from functools import lru_cache
import os
x,Y,z,Q=s.symbols('x Y z Q')
raw_bytes=Path(sys.argv[1]).read_bytes()
assert sha256(raw_bytes).hexdigest()=='fb765c06bb011e2b7460378f3d4775ce11af6b0965873278590241e5f890a1b1'
terms=json.loads(raw_bytes)
raw=s.Poly.from_dict({tuple(idx):s.Rational(n,d) for idx,n,d in terms},(x,Y,z,Q),domain=s.QQ)
assert not raw.is_zero and 0<=raw.degree(Y)<=3
@lru_cache(None)
def transf(d,lo,hi):
 den=lcm(int(lo.q),int(hi.q))
 a,b=int(lo*den),int((hi-lo)*den)
 H=lcm(*(comb(d,i) for i in range(d+1)))
 pa=[a**i for i in range(d+1)];pb=[b**i for i in range(d+1)];pd=[den**i for i in range(d+1)]
 tmp=[[comb(i,j)*pa[i-j]*pb[j]*(H//comb(d,j)) for j in range(i+1)] for i in range(d+1)]
 B=[]
 for r in range(d+1):
  B.append([sum(tmp[i][j]*comb(r,j) for j in range(min(i,r)+1))*pd[d-i] for i in range(d+1)])
 return B,den**d*H





# Separate δ subpanels reduce the physical loss rather than adding a high-degree expansion.
tlo,thi=F(17,25),F(7,10)
edges=[F(7,400),F(1,40),F(1,32),F(1,28),F(1,26)]
from itertools import pairwise
# Supporting exact inequalities for the time-independent analytic estimate.
assert F(162,125)**2>F(5,3)
assert 46*F(3,8)**45<F(3,4000)
assert 14*45**2*F(3,8)**18<F(3,4000)
rects=[]
for dl,dh in pairwise(edges):
 ds=(dl,dh) if dl<F(1,32) else (dl,(dl+dh)/2,dh)
 ts=(F(17,25),F(7,10)) if dl<F(1,32) else (F(17,25),F(69,100),F(7,10))
 for a,b in pairwise(ds):
  for x0,x1 in pairwise(ts):rects.append((a,b,x0,x1))
r=F(45); den=F(999,1000)
assert (F(15,4)/r+F(105,16)/r**2+F(567,16)/r**3+F(1,1000))/den<F(9,100)
assert (F(105,8)/r**2+F(945,32)/r**3+F(6237,32)/r**4+F(1,1000))/den<F(1,125)
assert F(31,60)+F(2,9)*F(9,100)+F(4,9)*F(1,125)<F(541,1000)
rects=[(F(0),F(7,400),F(17,25),F(7,10))]
for dl,dh,tlo,thi in rects:
 xi0=7//(4*dh)
 moment_factor=F(31,20)
 zl,zh=1-dh,1-dl
 ql,qh=(1+zl)*tlo/(1+tlo),(1+zh)*thi/(1+thi)
 xi_inv=F(4,7)*dh
 assert 0<ql<qh<1 and 1/xi_inv>=xi0>=45
 assert (F(3,2)+F(15,8)/xi0+F(63,8)/xi0**2+F(1,1000))/F(999,1000)<moment_factor
 print('begin physical delta leaf',dl,dh,tlo,thi,flush=True)
 deg=tuple(map(int,raw.degree_list()))
 def directed(d):
  box=((d,F(1)),(d,F(1)),(zl,zh),(ql,qh))
  X=np.zeros(tuple(n+1 for n in deg),dtype=object)
  scale=lcm(*(int(v.q) for v in raw.coeffs()))
  assert scale>0
  for idx,c in raw.terms():
   v=c*scale
   assert v.q==1
   X[idx]=int(v)
  for axis,((lo,hi),n) in enumerate(zip(box,deg)):
   assert lo<hi
   T,k0=transf(n,s.Rational(lo),s.Rational(hi))
   assert k0>0
   X=np.moveaxis(np.tensordot(np.array(T,dtype=object),X,axes=(1,axis)),0,axis)
   scale*=k0
  assert X.shape==tuple(n+1 for n in deg)
  corn=F(min(X[-1,-1,:,:].flat),scale)
  dx=F(deg[0]*max(np.diff(X,axis=0).flat),scale*(1-d)) if deg[0] else F(0)
  dy=F(deg[1]*max(np.diff(X,axis=1).flat),scale*(1-d)) if deg[1] else F(0)
  return corn,max(F(0),dx),max(F(0),dy)
 corner,dx,dy=directed(F(0))
 near,dxn,dyn=directed(F(4,5))
 assert corner==near
 # Conditional arcsine x, given Y=x*v: E[1-x|Y] <= (1-Y)/(1+2Y).
 # At xi>=45 the normalized low-Y displacement tail is <1/100.
 assert (F(13,30)*101*F(3,8)**9+F(3,4000))/(F(3,4)-F(3,4000))<F(1,100)
 assert F(5,13)*moment_factor+F(1,100)<F(61,100)
 loss=(dxn*F(541,1000)+dyn*moment_factor+(max(0,dx-dxn)+max(0,dy-dyn))*F(1,100))*xi_inv
 print('source_Q_bounds',ql,qh,'corner_lower',corner,'loss_upper',loss,'source_margin',corner-loss,flush=True)
 assert corner>loss
 print('PASS: strict moving positive witness on late scaled cell',flush=True)
print('PASS: early source rectangle through 7/10',flush=True)
os._exit(0)
