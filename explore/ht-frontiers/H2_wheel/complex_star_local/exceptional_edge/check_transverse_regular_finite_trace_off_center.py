import sys,pickle
from fractions import Fraction as F
from collections import defaultdict
from functools import lru_cache
from math import factorial
from sympy.polys.domains import QQ_I as Z
from sympy.polys.rings import ring
I=Z(0,1);rows=pickle.load(open(sys.argv[1],'rb'))
RR,w=ring('w',Z)
@lru_cache(None)
def gh(n):
 if n==0:return F(1)
 if n>0:return (F(n)-F(1,2))*gh(n-1)
 return gh(n+1)/(F(n)+F(1,2))
@lru_cache(None)
def normal(p,q):
 W=w**p*(1-w)**q
 def trace(P):
  return sum((c*Z(F(factorial(9-i))/(gh(5-i)*gh(5))) for (i,),c in P.items()),Z.zero)
 return trace(2*W),trace(2*w*W)
def beta(m,n):
 return Z(gh(m-5)*gh(n-5)/factorial(m+n-10))
def calc(a):
 C=1+a;b=-a/C;aa=Z(a.x,-a.y);alpha=a/C;albar=Z(alpha.x,-alpha.y);bta=-a;bbta=-aa
 det=alpha*bbta-albar*bta
 # xi/T=(X0+X1*w)+Xs*s at the midpoint v=1-w, similarly eta.
 X=(bta,(bbta-bta),-(bbta+bta))
 Y=(-alpha,(alpha-albar),(albar+alpha))
 X=tuple(z/det for z in X);Y=tuple(z/det for z in Y)
 tab=defaultdict(lambda:Z.zero)
 for (i,j,k,l,m,n,p,q,r,s),c in rows.items():
  K=r+s;d=p+q+K
  if d not in (8,9):continue
  z=c*a**(i+l)*b**(j+m)*C**(r-s)*Z(gh(r+1)*gh(s+1)*gh(4-K)/gh(7))
  e,f=i+j+k+p,l+m+n+q;key=p,q,e,f
  if d==9:tab[key+('1',)]+=z
  else:
   tab[key+('base',)]+=z
   dd=F(9,2)-K
   jp=-r+F(2*r+3,2)*F(2*s+3,2)/(1-dd)
   tab[key+('1',)]+=z*(Z(jp)-(j+m)/a)
   for name,k0 in [('i',i),('j',j),('l',l),('m',m)]:tab[key+(name,)]+=z*k0
 H,t=ring('zlong',Z); trace=H.zero
 out=Z.zero
 for p,q,e,f in sorted(set(k[:4] for k in tab)):
  get=lambda m:tab[p,q,e,f,m]
  assert not get('base'),(p,q,e,f,get('base'))
  m0,m1=normal(p,q)
  out+=m0*get('1')*beta(e,f)
  if get('1'):trace+=m0*get('1')*t**e*(1-t)**f
  for name,P,ee,ff,sign in [('i',X,e-1,f,1),('j',Y,e-1,f,1),('l',X,e,f-1,-1),('m',Y,e,f-1,-1)]:
   z=get(name)
   if z:
    out+=sign*z*((P[0]*m0+P[1]*m1)*beta(ee,ff)+P[2]*m0*beta(ee+1,ff))
    trace+=sign*z*((P[0]*m0+P[1]*m1)*t**ee*(1-t)**ff+P[2]*m0*t**(ee+1)*(1-t)**ff)
 Jac=(C*Z(C.x,-C.y))/(a*aa*Z(a.y,0))
 fact,rem=divmod(trace,t**9*(1-t)**9)
 assert not rem and len(fact.items())==1 and (0,) in fact
 assert out==sum((c*beta(k+9,9) for (k,),c in fact.items()),Z.zero)
 return -Jac*out,fact[(0,)]

base,base_trace=calc(I)
assert base==Z(F(109,40320),F(181,40320))
assert base_trace==Z(F(-13952,11025),F(-23168,11025))
aa=Z(F(1,10),1); bpoint,trpoint=calc(aa)
assert trpoint==Z(F(-2621117311744576,1502404258753125),F(-377171490836096,300480851750625))
assert bpoint==Z(F(40954957996009,10044257146560000),F(2946652272157,1004425714656000))
# This removes pi^2 and the positive real factor 1/(sqrt(2)*(101/100)^(7/2)).
weight=bpoint*I*aa**2*(1+I)/(8*(1+aa)**2)
assert weight==Z(F(-418491519838046659,3924572506361095680000),F(-512230737886093627,1308190835453698560000))
print("PASS: exact off-centre finite trace, both integrated benchmarks, and opposite weighted real sign at u=1/10")
