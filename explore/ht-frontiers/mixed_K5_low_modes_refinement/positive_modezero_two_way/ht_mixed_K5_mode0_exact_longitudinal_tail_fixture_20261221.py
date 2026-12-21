#!/usr/bin/env python3
"""Exact polynomial angular elimination for a physical K5 longitudinal tail fixture."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from runpy import run_path
P=Path(__file__).resolve().parent
base=P/'ht_mixed_K5_half_nodefree_elliptic_dual_series_20261221.py'
assert sha256(base.read_bytes()).hexdigest()=='954e30134671b4282cab3d1e2ce538579ded5669891249abd9f3b41ce610f25b'
I=run_path(str(base))
iv,sqroot,show=I['I'],I['sqrt'],I['show']
p=14
def con(x):return {(0,0):F(x)}
def sscale(a,c):return {ij:v*c for ij,v in a.items() if v*c}
def add(a,b):
 c=dict(a)
 for k,v in b.items():c[k]=c.get(k,F(0))+v
 return {k:v for k,v in c.items() if v}
def subtract(a,b):return add(a,sscale(b,-1))
def mul(a,b):
 c={}
 for (i,j),x in a.items():
  for (k,l),y in b.items():
   if i+k<=p:
    u=(i+k,j+l)
    c[u]=c.get(u,F(0))+x*y
 return {k:v for k,v in c.items() if v}
def series_apply(a,coeff,at=1):
 z=subtract(a,con(at));cur=con(1);ans={}
 for n,c in enumerate(coeff):
  if n:cur=mul(cur,z)
  ans=add(ans,sscale(cur,c))
 return ans
def inv(a):
 assert a[(0,0)]==1
 return series_apply(a,[F((-1)**n) for n in range(p+1)])
B=[F(1)]
for n in range(1,p+1):B.append(B[-1]*F(3-2*n,2*n))
def root(a):
 assert a[(0,0)]==1
 return series_apply(a,B)
t={(1,0):F(1)};v2={(0,2):F(1)};tv={(1,1):F(1)}
t2=mul(t,t); c2=subtract(con(1),v2)
def VV(v_i,c_i):
 q=add(add(con(1),sscale(tv,-2*v_i)),t2)
 rad=subtract(mul(q,q),sscale(mul(t2,c2),4*c_i*c_i))
 return inv(sscale(add(q,root(rad)),F(1,2)))
def angular(poly,n):
 assert all(j<=k for k,j in poly)
 return sum((s*(F(2,j+1)-F(2,j+3)) for (i,j),s in poly.items() if i==n and j%2==0),F(0))
def fixture():
 v=F(3,5);c=F(4,5)
 # actual retained X=(0,+3/5,4/5), Y=(0,−3/5,4/5),
 # s_x=s_y=0, h_xy=log4; exact K_xy=pi/16.
 X=VV(v,c);Y=VV(-v,c)
 m=sscale(mul(mul(t2,c2),mul(Y,Y)),c*c)
 cb=[F(1)]
 for n in range(1,p+1): cb.append(cb[-1]*F(2*n-3,2*n)*F(2*n-1,2*n+2))
 j=series_apply(m,cb,at=0)
 num=add(add(con(1),t2),sscale(tv,2))
 vden=add(mul(subtract(con(1),t2),subtract(con(1),t2)),sscale(mul(c2,t2),4))
 H=mul(mul(mul(num,inv(vden)),X),mul(root(Y),j))
 assert H[(0,0)]==1 and H[(1,1)]==F(13,5)
 assert all(angular(H,n)==0 for n in range(1,p+1,2))
 r=F(1,16);T=F(1,64)
 # Physical retained K_xy multiplied into C_sigma, but external retained site
 # measures and global prefactor 128 sqrt(pi) are not included.
 C=c*sqroot(c)/(32*sqroot(2))
 print('retained X=(0,3/5,4/5), Y=(0,-3/5,4/5), both full transverse tails T=1/64')
 for e in (0,3):
  trunc=sum((T**(n+e+1)*angular(H,n)/(n+e+1) for n in range(p+1)),F(0))
  rem=F(4,3)*2*T**(e+1)/F(e+p+2)*(T/r)**(p+1)/(1-T/r)
  Iout=C*iv(trunc-rem,trunc+rem)
  print('positive' if e==0 else 'negative','S tail weighted K_xy',show(Iout),'pre-normalization tail bound',rem)
if __name__=='__main__':fixture()
