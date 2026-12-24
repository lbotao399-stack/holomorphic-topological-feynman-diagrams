import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I as F
from math import factorial
R,z,y=ring('z,y',F); i=F.imag_unit
def q(a,b=1):return F.convert(s.Rational(a,b))
def trunc(t,d=10):return R.from_dict({e:c for e,c in t.items() if e[0]<=d})
mul=lambda a,b:trunc(a*b)
def pw(a,j):
 v=R.one
 for _ in range(j):v=mul(v,a)
 return v
def inv(f):
 a=f.get((0,0),F.zero)
 assert a and all(not m[1] for m in f if not m[0])
 r=trunc(f/a-1)
 return sum((-1)**j*pw(r,j) for j in range(11))/a
A=sum(F.convert(s.binomial(s.Rational(1,2),j))*(z*y)**(2*j) for j in range(7))
E=A-R.one-q(1,2)*z*z*y*y
lag=R.from_dict({(e[0]-2,e[1]):-c for e,c in E.items()})
gauss=sum(pw(lag,j)/factorial(j) for j in range(6))
weight=mul(gauss,inv(trunc(A)))
a=(q(2),q(1,3));b=(q(1),q(2,5));d=(q(7,17),q(-3,11))
neg=lambda a:tuple(-w for w in a)
dot=lambda u,v:u[0]*v[0]+u[1]*v[1]
def cshift(c,p,K):return (p[0]-c[0],p[1]-c[1])
def massive(K):
 Q=R.zero
 for cs,I in [([a,b,neg(b)],b),([b,a,neg(a)],a)]:
  for c in cs:
   w=(-i*trunc(A)-K*z*z*c[0],z*y-K*z*z*c[1]);v=trunc(dot(w,w))
   pref=mul(mul(trunc(-2*dot(d,w)*dot(I,w)),inv(v)),inv(v+4))
   others=[p for p in cs if p!=c]
   for p in others:
    xy=cshift(c,p,K)
    den=trunc(2*(-i*A*xy[0]+z*y*xy[1])+K*z*z*dot(xy,xy))
    pref=mul(pref,inv(den))
   Q+=q(8,K*K)*pref
 Q=mul(Q,weight)
 # Simple m2 uses its own q=-1 saddle and propagator denominator.
 w=(-i*trunc(A),z*y);U=K*K*z**4
 Ja=3+U*dot(a,a);Jb=3+U*dot(b,b)
 ha=trunc(Ja*Ja-4*U*dot(a,w)**2);hb=trunc(Jb*Jb-4*U*dot(b,w)**2)
 sm=mul(mul(trunc(-dot(d,w)*(Ja*dot(b,w)+Jb*dot(a,w))),inv(ha)),inv(hb))
 return Q+8*mul(mul(sm,weight),z**4)
def get(Q,t):
 ans=F.zero
 for (j,e),coef in Q.items():
  if j==2*t and e%2==0:
   ans+=coef*int(s.factorial2(e-1) if e else 1)
 return ans.x

expected={(4,2):q(68303208775687,1533633750000),(5,2):q(239838348111164879,552108150000000),(4,3):q(51095642155309,511211250000),(5,3):q(10688165280815989,10825650000000)}
for K in [2,3]:
 P=massive(K)
 for t in [4,5]:assert get(P,t)==expected[t,K].x
print('four exact direct simple-pole vs parameter-derivative coefficients agree')
