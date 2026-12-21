import sys,time,math,functools,json
from collections import defaultdict
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
S,zu,zv,zp,bu,bv,bp,tu,tv,tp,a,b,P,c,d,Q=ring('zu,zv,zp,bu,bv,bp,tu,tv,tp,a,b,P,c,d,Q',QQ)
def star(z,bz,t,A,B,R):
 l=(t,-2*bz);p=(tp,-2*bp);K=-2*bp*t+2*tp*bz
 LB=(-2*bp,0);Le=(0,-4);Be=4*tp
 E=[LB[i]*A**2*B**2*R-K*((l[i]-p[i])*A**2*(B+R)+l[i]*B**2*(A+R)) for i in range(2)]
 F=[K*(-A*(l[i]-p[i])*(z+A*zp)+B*l[i]*(zp*R-z-A*zp))+A*B*R*(Le[i]*K+Be*(l[i]+A*p[i]-R*l[i])) for i in range(2)]
 return l,E,F
lu,Eu,Fu=star(zu,bu,tu,a,b,P);lv,Ev,Fv=star(zv,bv,tv,c,d,Q)
det=lambda l,r:l[0]*r[1]-l[1]*r[0]
U=det(Fu,Eu)
V=-((zv+c*zp)*det(Ev,lv)+c*d*det(Fv,lv))
# U denominator a^5 b^5 P^5, V denominator c^6 d^3 Q^3.

from fractions import Fraction as F
from collections import defaultdict
# Laurent exponents in z,zbar,t,a,b,P, with numerator z included for the u-side local factor.
UU=defaultdict(lambda:QQ(0));VV=defaultdict(lambda:QQ(0))
for k,c in (zu*U).items():
 u,v,p,bu0,bv0,bp0,ut,vt,pt,A,B,P0,C,D,Q0=k
 assert v==bv0==vt==C==D==Q0==0
 UU[u+bu0+ut,A-5,B-5,P0-5]+=abs(c)
for k,c in V.items():
 u,v,p,bu0,bv0,bp0,ut,vt,pt,A,B,P0,C,D,Q0=k
 assert u==bu0==ut==A==B==P0==0
 VV[v+bv0+vt,C-6,D-3,Q0-3]+=abs(c)
def norms(poly,r0,r1,d0,d1):
 P0=1+r0+d0;P1=1+r1+d1
 assert r0>0 and d0>0
 v=g=QQ(0)
 for (j,e,k,p),c in poly.items():
  cc=c*(r0 if e<0 else r1)**e*(d0 if k<0 else d1)**k*(P0 if p<0 else P1)**p
  vv=cc*r1**j
  v+=vv;g+=vv*(QQ(abs(e))/r0+QQ(abs(k))/d0+QQ(2*abs(p))/P0)
  if j:g+=cc*j*r1**(j-1)
 return v,g
D0=QQ(1,2**int(sys.argv[1]));N=int(sys.argv[2]);h=QQ(1,8)
cut=[QQ(i,8) for i in [1,2,4,6,7,8,9,10,12,16,24,32,48,64]]
ans=QQ(0)
for aa,AA in zip(cut,cut[1:]):
 for i in range(N):
  a=aa+(AA-aa)*i/N; A=aa+(AA-aa)*(i+1)/N
  bmin=max(h,a-1,1-A);bmax=1+A
  for j in range(N):
   b=bmin+(bmax-bmin)*j/N;B=bmin+(bmax-bmin)*(j+1)/N
   U0,Ug=norms(UU,a-D0,A+D0,b-D0,B+D0)
   V0,Vg=norms(VV,a-D0,A+D0,b-D0,B+D0)
   ans+=(A-a)*(B-b)*B*(A+D0)**2*(V0*Ug+U0*Vg)
print('active both-focal-trim collision tube',float(ans*D0**4/128), 'delta',float(D0),'grid',N,flush=True)
