import sys
from sympy.polys.domains import QQ_I as D
from sympy.polys.rings import ring
from fractions import Fraction as F
from functools import lru_cache
R,y=ring('y',D)
a=D(0,1); b=-(1+a)/2
rows={tuple(v[:8]):v[-1] for v in (list(map(int,line.split())) for line in open(sys.argv[1])) if v[8:10]==[0,0]}
def ev(x,z):
 x,z=D(x),D(z); X,Z=1-x,1-z
 U=a*b*x*y+a*x*z+b*y*z
 V=a*b*X*(1-y)+a*X*Z+b*(1-y)*Z
 rho=tuple(R(v) for v in (a*x,b*y,z,a*X,b*(1-y),Z,U,V))
 @lru_cache(None)
 def pw(j,k):return rho[j]**k
 N=R.zero
 for k,n in rows.items():
  t=R(n)
  for j in range(8):
   if k[j]:t*=pw(j,k[j])
  N+=t
 return N
print('row max',max(k[1]+k[4]+k[6]+k[7] for k in rows))
for x,z in [(F(1,5),F(3,5)),(F(1,5),F(7,10)),(F(3,10),F(1,10))]:
 N=ev(x,z);print(N.degree(),N.LC)
import sympy as s
m,d=s.symbols('m d',real=True)
A=s.I*(m*m-d*d); B=d-s.I*m
C=-d+s.I*((1-m)**2-d*d-(1-m)); E=d+s.I*(1-m)
assert s.expand(E*A-B*C)==2*d*d
x,z=F(1,5),F(3,5);m,d=(x+z)/2,(x-z)/2
A=D(0,m*m-d*d);B=D(d,-m)
C=D(-d,(1-m)**2-d*d-(1-m));E=D(d,1-m)
N=ev(x,z)
# t = lambda r, lambda²=B/E. After stripping lambda^-9, evaluate the
# residue at r=1 of the rational differential in r.
rr=s.symbols('r')
rr1=rr+1; bb=D.to_sympy(B); cc=D.to_sympy(C); ee=D.to_sympy(E); aa=D.to_sympy(A)
w=bb*(rr1**2-1)
v=aa-cc*bb/ee*rr1**2
# Multiplication by (r-1)^3 at r=1 leaves only degree 10..12.
tmp=0
for j in [10,11,12]:
 tmp+=D.to_sympy(N.get((j,),D.zero))*v**j*(bb*(rr+2))**(9-j)*rr**(12-j)
tmp=tmp*rr1**(-10)
res=s.simplify(s.diff(tmp,rr,2).subs(rr,0)/(2))
assert res!=0
print('nonzero log coefficient, after removal of nonzero scale',res)
