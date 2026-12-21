import sys,pickle
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from math import factorial,comb,prod
from sympy.polys.domains import QQ,QQ_I
from sympy.polys.rings import ring
@lru_cache(None)
def gh(n):
 if n==0:return F(1)
 return (F(n)-F(1,2))*gh(n-1) if n>0 else gh(n+1)/(F(n)+F(1,2))
def rf(x,n):return prod((x+j for j in range(n)),start=F(1))
def bn(x,n):return rf(x-n+1,n)/factorial(n)
@lru_cache(None)
def ang(k,l,n):
 q=k+l;d=F(9,2)-q
 init=F(factorial(5-k)*factorial(5-l))*gh(q-5)/gh(7)
 A,B,C,e=F(6-k),F(6-l),1+d,-k-d
 return init*sum(rf(A,j)*rf(B,j)*bn(e-j,n-j)/(rf(C,j)*factorial(j)) for j in range(n+1))
R=pickle.load(open(sys.argv[1],'rb')); assert len(R)==15842
D=QQ_I.frac_field('u');u=D.gens[0];I=D(QQ_I(0,1));a=u+I;aa=u-I;C=1+a;CC=1+aa
Q,A=ring('a',QQ)
M=25
agg=defaultdict(F)
for (i,j,k,l,m,n,p,q,r,t),c in R.items():
 d=4-p-q
 if not 0<=d<=2:continue
 for x in range(min(d,i)+1):
  for y in range(min(d-x,j)+1):
   for X in range(min(d-x-y,l)+1):
    for Y in range(min(d-x-y-X,m)+1):
     g=x+y+X+Y
     mult=comb(i,x)*comb(j,y)*comb(l,X)*comb(m,Y)*(-1)**(j+m+X+Y)
     for hz in range(d-g+1):
      for ell in range(min(j+m,hz)+1):
       B=r-t-j-m; az=i+j+l+m+2-ell
       agg[p,q,d-g-hz,x+X,y+Y,i+j+k-x-y,l+m+n-X-Y,az,B]+=c*mult*comb(j+m,ell)*(-1)**ell*ang(r,t,hz-ell)
T=defaultdict(lambda:Q.zero)
@lru_cache(None)
def mon(i,j):
 assert min(i,j+M)>=0
 return A**i*(1+A)**(j+M)
for (*k,i,j),c in agg.items():
 if c:T[tuple(k)]+=QQ(c)*mon(i,j)
print('groups',len(T),flush=True)
S,s,z,v=ring('s z v',D)
delta=a*aa*(1/CC-1/C)
X=(-a*(v-s)-aa*(z-s))/delta
Y=(-a/C*(v-s)-aa/CC*(z-s))/delta
# Actual y is related by eta/T= -(bar(alpha)(z-s)+alpha(v-s))/Delta.
K=a/C*X+Y; XY=X*Y
P=(s*z,s*K-a*a/C*XY,a/C*XY)
V=((1-s)*(1-z),-(1-s)*K-a*a/C*XY,a/C*XY)
def Pw(W,p,h):
 if h==0:return W[0]**p
 if h==1:return p*W[0]**(p-1)*W[1] if p else S.zero
 return (p*W[0]**(p-1)*W[2] if p else S.zero)+(comb(p,2)*W[0]**(p-2)*W[1]**2 if p>=2 else S.zero)
@lru_cache(None)
def stars(p,q,h):
 return sum((Pw(P,p,j)*Pw(V,q,h-j) for j in range(h+1)),S.zero)
@lru_cache(None)
def ev(p_as):
 return sum((D(c)*a**j for (j,),c in p_as),D.zero)
# Direct multivariate expansion over the fraction field is avoidable:
# numeric factors in moments of basis monomials s^e(1-s)^f z^k v^l.
A0=defaultdict(lambda:D.zero)
@lru_cache(None)
def small(p,q,h,x,y):
 return stars(p,q,h)*X**x*Y**y
for (p,q,h,x,y,e,f),P0 in T.items():
 if P0:
  c=ev(tuple(P0.items()))
  for (ms,mz,mv),cc in small(p,q,h,x,y).items():
   A0[e+ms,f,mz,mv]+=c*cc
ZH,zz=ring('z',QQ)
@lru_cache(None)
def zmom(k,l):
 pol=zz**k*((2-zz)**(l+1)-(-zz)**(l+1))/QQ(l+1)
 return sum(c*QQ(F(factorial(9-j))/(gh(5-j)*gh(5))) for (j,),c in pol.items())
pp=defaultdict(lambda:D.zero)
for (e,f,k,l),cc in A0.items():
 if not cc:continue
 c=cc*D(zmom(k,l))/(a*a*C**M)
 for j in range(f+1):pp[e+j]+=c*(-1)**j*comb(f,j)
p0={k:v for k,v in pp.items() if v}
import sympy as sy
ss=sy.symbols('s')
expected=sy.Poly(ss**8*(1-ss)**8*(105*ss**2-105*ss-4),ss)
assert set(p0)=={k for (k,),c in expected.terms()}
for (k,),c in expected.terms():
 assert p0[k]==D(int(c))*2**20*a**6/(2837835*C**3)
beta=lambda k: gh(k)**2/factorial(2*k)
mass=beta(4)+F(4,105)*beta(3)
assert mass==F(863,688128)
assert 2**20*mass/F(27027)==F(27616,567567)
r=sy.symbols('u',real=True); ai=r+sy.I; ci=1+ai
P=sy.Poly(sy.re(sy.expand(-ai**8*sy.conjugate(ci)**5)),r)
assert P.all_coeffs()==[-1,-5,-12,0,70,214,340,308,95,-125,-176,-92,-12,4]
assert P.count_roots(-sy.oo,sy.oo)==5 and sy.degree(sy.gcd(P,P.diff()))==0
assert P.eval(-1)==0
for l,h in [(F(-9,14),F(-7,11)),(F(4,29),F(1,7)),(F(7,9),F(11,14)),(F(34,13),F(21,8))]:
 assert P.count_roots(l,h)==1
print("PASS: exact all-real-u singular quartic tangent trace and five weighted real-part roots")
