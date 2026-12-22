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





zl,zh=F(25,26),F(393,400)
tlo,thi=F(3,8),F(19,50)
ql,qh=F(153,286),F(15067,27600)
assert ql==(1+zl)*tlo/(1+tlo) and qh==(1+zh)*thi/(1+thi)<1
xi_inv=F(2,91)
assert xi_inv==F(4,7)*(1-zl) and 1/xi_inv>=45
# Analytic moment proof, independent of physical time:
# the occurrences of 3/8 are upper bounds for exp(-1), not t.
assert 46*F(3,8)**45<F(3,4000)
assert 10*45**2*F(3,8)**22<F(3,4000)
assert (F(3,2)+F(5,6)*F(15,4)/45+F(1,1000))/F(999,1000)<F(8,5)

box=((F(0),F(1)),(F(0),F(1)),(zl,zh),(ql,qh))
assert box[0]==box[1]==(F(0),F(1))
deg=tuple(map(int,raw.degree_list()))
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
corner=F(min(X[-1,-1,:,:].flat),scale)
dx=F(deg[0]*max(np.diff(X,axis=0).flat),scale) if deg[0] else F(0)
dy=F(deg[1]*max(np.diff(X,axis=1).flat),scale) if deg[1] else F(0)
loss=(max(dx,F(0))+max(dy,F(0)))*F(8,5)*xi_inv
print('source_Q_bounds',ql,qh,'corner_lower',corner,'loss_upper',loss,'source_margin',corner-loss,flush=True)
assert corner>loss
print('PASS: strict moving positive witness on late scaled cell',flush=True)
os._exit(0)
