import sys,pickle
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from math import factorial,comb
from sympy.polys.domains import QQ,QQ_I
from sympy.polys.rings import ring
Q,aw=ring('a',QQ)
D=QQ_I.frac_field('u'); u=D.gens[0]; I=D(QQ_I(0,1))
a=u+I; aa=u-I; C=1+a; CC=1+aa
R=pickle.load(open(sys.argv[1],'rb'))
assert len(R)==15842
@lru_cache(None)
def gh(n):
 if n==0:return F(1)
 if n>0:return (F(n)-F(1,2))*gh(n-1)
 return gh(n+1)/(F(n)+F(1,2))
T=defaultdict(F)
M=20
for (i,j,k,l,m,n,p,q,r,s),c in R.items():
 K=r+s;deg=p+q+K
 if deg not in (8,9):continue
 coeff=c*(-1)**(j+m)*gh(r+1)*gh(s+1)*gh(4-K)/gh(7)
 A=i+j+l+m; B=r-s-j-m
 e,f=i+j+k+p,l+m+n+q; key=(p,q,e,f)
 assert B+M>=0
 if deg==9:T[key+('1',A,B)]+=coeff
 else:
  T[key+('base',A,B)]+=coeff
  d=F(9,2)-K
  jp=-r+F(2*r+3,2)*F(2*s+3,2)/(1-d)
  T[key+('1',A,B)]+=coeff*jp
  if j+m:
   assert A>0
   T[key+('1',A-1,B)]-=coeff*(j+m)
  for n,h in [('i',i),('j',j),('l',l),('m',m)]:
   if h:T[key+(n,A,B)]+=coeff*h
@lru_cache(None)
def mon(A,B):return aw**A*(1+aw)**(B+M)
TAB=defaultdict(lambda:Q.zero)
for (*key,A,B),c in T.items():
 if c:TAB[tuple(key)]+=QQ(c)*mon(A,B)
W,w=ring('w',QQ)
@lru_cache(None)
def moment(p,q):
 h=2*w**p*(1-w)**q
 def tr(z):
  return sum((F(int(c.numerator),int(c.denominator))*F(factorial(9-j))/(gh(5-j)*gh(5)) for (j,),c in z.items()),F(0))
 return tr(h),tr(w*h)
S=defaultdict(lambda:Q.zero)
def add(k,e,f,x):
 if not x:return
 assert e>=0 and f>=0
 for j in range(f+1):
  S[k,e+j]+=(-1)**j*comb(f,j)*x
for p,q,e,f in sorted(set(k[:4] for k in TAB)):
 get=lambda name:TAB[p,q,e,f,name]
 assert not get('base')
 m0,m1=moment(p,q)
 add('const',e-9,f-9,QQ(m0)*get('1'))
 for name,label,ee,ff,sign in [('i','x',e-10,f-9,1),('j','y',e-10,f-9,1),('l','x',e-9,f-10,-1),('m','y',e-9,f-10,-1)]:
  z=sign*get(name)
  add(label+'0',ee,ff,QQ(m0)*z)
  add(label+'1',ee,ff,QQ(m1)*z)
  add(label+'s',ee+1,ff,QQ(m0)*z)
J=(C*CC)/(a*aa)
alpha=a/C; aa1=aa/CC
det=a*aa*(1/CC-1/C)
X=(-a,a-aa,a+aa);Y=(-alpha,alpha-aa1,alpha+aa1)
weight={'const':D.one,**{k+n:v/det for k,vals in [('x',X),('y',Y)] for n,v in zip(('0','1','s'),vals)}}
def ev(p):
 return sum((D(c)*a**j for (j,),c in p.items()),D.zero)
poly=defaultdict(lambda:D.zero)
for (k,n),v in S.items():
 if v:poly[n]+=weight[k]*ev(v)/C**M
poly={k:v for k,v in poly.items() if v}

assert set(poly)=={0}
g=99*u**3+(-26+99*I)*u**2+(73+10*I)*u-36+145*I
assert poly[0]==-D(F(512,11025))*a**4*g/(aa*C**3)
ans=-J*D(F(35,32768))*poly[0]
assert ans==a**3*CC*g/(20160*aa**2*C**2)
assert 10**2-4*99*145<0
import sympy as S
r=S.symbols('u',real=True);i=S.I
gg=99*r**3+(-26+99*i)*r**2+(73+10*i)*r-36+145*i
sign=S.Poly(S.re(S.expand((i-1)*(r+i)**7*(1+r-i)**5*gg)),r)
assert sign.all_coeffs()==[-99,-766,-3069,-6232,-5550,9300,39834,74816,87313,67450,24031,-12568,-25952,-17120,-5084,288]
assert sign.count_roots(-S.oo,S.oo)==3
assert S.degree(S.gcd(sign,sign.diff()))==0
for lo,hi in [(S.Rational(1,21),S.Rational(1,20)),(S.Rational(11,16),S.Rational(9,13)),(S.Rational(23,12),S.Rational(25,13))]:
 assert sign.count_roots(lo,hi)==1
print("PASS: exact all-real-u finite trace factorization and normalized rational shape dependence, three isolated weighted real-part sign transitions")
