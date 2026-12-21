import sympy as s
r,B,z,v=s.symbols('r B z v')
A=r*B;n=A+2*z;j=B+z;a=-2+A*z;b=-1+B*z
P=15*j*a**3-(6*j+15*n)*a*a*b+(-9*j+6*n)*a*b*b+9*n*b**3+a*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+b*(33*j*j*n-42*j*n*n+9*n**3)
p=s.Poly(s.expand(P),z)

from fractions import Fraction as Q
from itertools import product
point=lambda x:(Q(x),Q(x))
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 v=[x*y for x,y in product(a,b)];return min(v),max(v)
def inv(a):
 assert a[0]*a[1]>0
 return 1/a[1],1/a[0]
def scale(a,b):return mul(a,point(b))
def box(f,boxes,vs):
 polys=s.Poly(f,*vs)
 out=point(0)
 for ds,c in polys.terms():
  h=point(c)
  for d,iv in zip(ds,boxes):
   for i in range(d):h=mul(h,iv)
  out=add(out,h)
 return out
def cubic(x):return ((5153*x-4085)*x-568)*x+588
assert all(cubic(x)%43 for x in range(43)) and 5153%43
def bis(f,a,b,N=30):
 assert f(a)<=0<=f(b)
 for _ in range(N):
  m=(a+b)/2
  if f(m)<0:a=m
  else:b=m
 return a,b
RI=bis(cubic,Q(-366,1000),Q(-365,1000))
def R(f):return box(f,[RI],[r])
VI=mul(R(30-171*r),inv(R(3*(r-1)*(5*r+3)*(r-2))))
BI=bis(lambda b:b*b-VI[0],Q(14,5),Q(29,10))[0],bis(lambda b:b*b-VI[1],Q(14,5),Q(29,10))[1]
SI=mul(R(2-r),BI)
assert 44<SI[0]*SI[0]<SI[1]*SI[1]<49
M=box(r,[RI],[r])
K=mul(M,inv(scale(R(2-r),2)))
sneg=[]; spos=[]
for D in range(7,75,2):
 W=add(scale(K,D),point(-Q(1,2)))
 p0=int((sum(W)/2+Q(1,2))//1)
 assert p0-Q(1,2)<W[0]<=W[1]<p0+Q(1,2)
 Z=scale(mul(SI,add(point(p0),scale(W,-1))),Q(1,D))
 V=box(P,[RI,BI,Z],[r,B,z]);assert V[0]*V[1]>0
 if D<=13:
  M=add(point(p0),scale(W,-1))
  assert add(mul(M,M),mul(scale(inv(SI),D),scale(inv(SI),D)))[1]<4
 (spos if V[1]<0 else sneg).append(D)
 assert (2*p0+1)*(p0+(D+1)//2)!=0 and abs(2*p0+1)!=abs(p0+(D+1)//2)
assert sneg==[13,15,17,27,39]
coarse=[(Q(-366,1000),Q(-365,1000)),(Q(14,5),Q(29,10))]
coef=[box(p.nth(k),coarse,[r,B]) for k in range(5)]
u=Q(7,150)
assert coef[0][1]+sum(max(abs(a),abs(b))*u**k for k,(a,b) in enumerate(coef[1:],1))<0
print('all D>=7: negative S2 only at',sneg)
