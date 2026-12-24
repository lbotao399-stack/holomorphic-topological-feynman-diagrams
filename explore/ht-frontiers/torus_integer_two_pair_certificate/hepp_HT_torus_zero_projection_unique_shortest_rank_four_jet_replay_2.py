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
from fractions import Fraction
from collections import defaultdict
N=6
X,Y,W=s.symbols('CX CY VAR',real=True)
def const(v):return {(0,0):s.sympify(v)} if v else {}
def add(*args):
 z=defaultdict(int)
 for a in args:
  for key,c in a.items():z[key]+=c
 return {k:s.expand(v) for k,v in z.items() if v!=0}
def mul(a,b):
 z=defaultdict(int)
 for (p,q),v in a.items():
  for (r,u),w in b.items():
   if p+r<=N:z[p+r,q+u]+=v*w
 return {k:s.expand(v) for k,v in z.items() if v!=0}
def scale(a,b):return {k:v*b for k,v in a.items()}
def sh(a,shift):return {(p+shift,q):v for (p,q),v in a.items() if 0<=p+shift<=N}
def powers(a,maxn):
 arr=[const(1)]
 for z in range(maxn):arr.append(mul(arr[-1],a))
 return arr
T={(2,2):s.Integer(1),(4,0):K*K*W}
N=8
Apow=powers(T,4)
a_minus=add(*(scale(Apow[k],s.binomial(s.Rational(1,2),k)) for k in range(1,5)))
phase=sh(scale(add(a_minus,{(2,2):-s.Rational(1,2)}),-1),-2)
N=6
exp=add(*(scale(a,1/s.factorial(k)) for k,a in enumerate(powers(phase,3))))
def inva(l):return add(*(scale(Apow[k],s.binomial(-s.Rational(l,2),k)) for k in range(4) if k<=N//2))
dxshift=add(scale({k:v for k,v in a_minus.items() if k[0]<=N},-i),{(2,0):-K*X})
dyshift={(1,1):s.Integer(1),(2,0):-K*Y}
xp=powers(dxshift,3);yp=powers(dyshift,6)
def taylor(H,ox,lim):
 return add(*(scale(mul(xp[a],yp[b]),eval0(s.diff(H,x,ox+a,y,b))/(s.factorial(a)*s.factorial(b))) for a in range(lim//2+1) for b in range(lim+1-2*a)))
def gauss(E,p):
 return s.expand(sum(v*(s.factorial2(q-1) if q else 1) for (n,q),v in E.items() if n==p and q%2==0))
q=x*x+y*y
def group(H):
 H0=taylor(H,0,6);Hx=taylor(H,1,4);Hxx=taylor(H,2,2)
 z=add(mul(inva(3),H0),sh(scale(mul(inva(3),Hx),2*i),2),sh(scale(mul(inva(4),H0),3),2),
  sh(scale(mul(inva(3),Hxx),-1),4),sh(scale(mul(inva(4),Hx),3*i),4),sh(scale(mul(inva(5),H0),3),4))
 data=mul(exp,z)
 return [gauss(data,p) for p in [4,6]]
def simple(a,b,d):
 global xp,yp,phase,exp
 Z=s.symbols('u',real=True);J=q+4;xx=a[0]*x+a[1]*y;yy=b[0]*x+b[1]*y
 Pa=(J+Z*a.dot(a))**2-4*Z*xx*xx;Pb=(J+Z*b.dot(b))**2-4*Z*yy*yy
 H=-8*(d[0]*x+d[1]*y)*((J+Z*a.dot(a))*yy+(J+Z*b.dot(b))*xx)/(Pa*Pb*(q+9))
 H0=H.subs(Z,0)
 oldxp,oldyp=xp,yp
 xp=powers({(2,2):-i/2,(4,4):i/8},2);yp=powers({(1,1):s.Integer(1)},4)
 data=taylor(H0,0,4)
 xp,yp=oldxp,oldyp
 ex0={(0,0):s.Integer(1),(2,4):s.Rational(1,8),(4,6):-s.Rational(1,16),(4,8):s.Rational(1,128)}
 a0={(0,0):s.Integer(1),(2,2):-s.Rational(1,2),(4,4):s.Rational(3,8)}
 g=mul(mul(ex0,a0),data)
 return [s.factor(8*gauss(g,p)+(8*K*K*eval0(s.diff(H,Z).subs(Z,0)) if p==4 else 0)) for p in [0,2,4]]

S,T=s.symbols('S T',real=True,nonzero=True)
def value(n,j,A,B):
 a=s.Matrix([n,A]);b=s.Matrix([j,B]);d=s.Matrix([D,E])
 outs=[]
 for vs,I,labels in [([a,b,-b],b,(n,j,-j)),([b,a,-a],a,(j,n,-n))]:
  H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
  c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
  ps=group(H)
  outs.append([moment(z.subs({X:c[0],Y:c[1],W:V}),labels) for z in ps])
 pp=n+j; SS=A+B
 sm=[s.Rational(8,27)*D*pp,(7*D*pp-8*E*SS)/27]
 vv=[s.factor(sum(oo[k] for oo in outs)+sm[k]) for k in range(2)]

 assert s.cancel(vv[0]-(f2[0]*D+f2[1]*E))==0
 assert s.cancel(vv[1]-(f3[0]*D+f3[1]*E))==0
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]

value(1,0,A,B)
assert simple(s.Matrix([1,A]),s.Matrix([0,B]),s.Matrix([D,E]))==[
 8*D/27, -(8*A*E+8*B*E-7*D)/27,
 -(768*A*A*D*K*K+432*A*E+384*B*B*D*K*K+432*B*E+1280*D*K*K-513*D)/3888] or all(s.cancel(i-j)==0 for i,j in zip(simple(s.Matrix([1,A]),s.Matrix([0,B]),s.Matrix([D,E])),[
 8*D/27, -(8*A*E+8*B*E-7*D)/27,
 -(768*A*A*D*K*K+432*A*E+384*B*B*D*K*K+432*B*E+1280*D*K*K-513*D)/3888]))
print('direct zero-label S2, S3 and complete simple m2 S4 checked')
