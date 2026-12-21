
import sympy as s
from math import factorial as F,comb
from functools import lru_cache
K,A,B,D,E=s.symbols('K A B D E',real=True,nonzero=True);x,y=s.symbols('x y');i=s.I;t=s.symbols('t:3',real=True)
@lru_cache(maxsize=None)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
@lru_cache(maxsize=None)
def ml(deg,labels):
 out={}
 if len(set(labels))==3:
  for j in range(3):
   for l in range(deg[j]+1):
    d=tuple(l if q==j else deg[q] for q in range(3))
    p=sum(d)+2
    out[p]=out.get(p,0)+2*comb(deg[j],l)*Dder(labels,j,d)
 elif len(set(labels))==2:
  z=s.symbols('z')
  r0=next(j for j in range(3) if labels.count(labels[j])==1)
  rr=[j for j in range(3) if j!=r0];a,b=(deg[j] for j in rr)
  f=2*s.Rational(F(a)*F(b),F(a+b+1))*z**deg[r0]*(1-z)**(a+b+1)
  delta=labels[r0]-labels[rr[0]]
  for k in range(sum(deg)+2):
   d=s.diff(f,z,k)
   out[k+1]=(-1)**k*(d.subs(z,1)-d.subs(z,0))/delta**(k+1)
 else:raise ValueError(labels)
 return tuple((k,w) for k,w in out.items() if w)
def moment(P,labels):
 out={}
 for (a,b,c,k),v in s.Poly(P,*t,K).terms():
  for j,f in ml((a,b,c),labels):
   val=s.re(v*i**(-j))*f
   if val:out[k-j]=out.get(k-j,0)+val
 return s.factor(sum(v*K**k for k,v in out.items()))
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))
def test(n,j):
 a=s.Matrix([n,A]);b=s.Matrix([j,B]);d=s.Matrix([D,E])
 outs=[]
 for vs,I,labels in [([a,b,-b],b,(n,j,-j)),([b,a,-a],a,(j,n,-n))]:
  q=x*x+y*y; H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
  U=15*H/8+3*i*s.diff(H,x)/2+s.diff(H,y,2)/2
  C=5*H/4+i*s.diff(H,x)/2
  c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
  derv=lambda p,k:sum(comb(k,j)*c[0]**(k-j)*c[1]**j*eval0(s.diff(p,x,k-j,y,j)) for j in range(k+1))
  e=K*K*V/2
  P1=eval0(U)-K*derv(H,1)-e*eval0(H)
  P2=K*K*derv(H,2)/2-K*K*V*eval0(C)-K*derv(U,1)-e*(eval0(U)-K*derv(H,1))+e**2*eval0(H)/2
  outs.append([moment(P1,labels),moment(P2,labels)])
 S2m2=8*D*(n+j)/27
 U1=s.factor(sum(r[0] for r in outs)); U2=s.factor(sum(r[1] for r in outs)+S2m2)
 alpha,beta=s.symbols('alpha beta')
 if (n,j)==(1,0):
  assert U1==0
  target=2*(alpha*(9*A*A+6*A*B-15*B*B-19)+beta*(-15*A*A+6*A*B+9*B*B+9+52*A/B))/27
  assert s.cancel(U2.subs({D:alpha-A*beta/B,E:beta/B})-target)==0
 if (n,j)==(1,-1):
  assert U1==0
  target=((alpha+beta)*(28-(A-B)**2)+4*(alpha-beta)*(A+B)*(A-B))/18
  assert s.cancel(U2.subs({D:(alpha-beta-(alpha+beta)*(A-B)/(A+B))/2,E:(alpha+beta)/(A+B)})-target)==0
 if (n,j)==(1,1):
  target=-2*(alpha+beta)/9+8*(alpha-beta)*(A+B)/(9*(A-B))
  assert s.cancel(U1.subs({D:(alpha+beta-(alpha-beta)*(A+B)/(A-B))/2,E:(alpha-beta)/(A-B)})-target)==0
  # A separate S2 expression exists here but generic S1 already leads.
 print(n,j,'exact generic first-jet formulas verified',flush=True)
for a,b in [(1,0),(1,-1),(1,1)]:
 test(a,b)

