
import sympy as s
from math import factorial as F,comb
K=s.symbols('K',nonzero=True,real=True);x,y=s.symbols('x y');i=s.I;t=s.symbols('t:3',real=True)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
from functools import lru_cache
@lru_cache(maxsize=None)
def exact_moment_laurent(deg, labels):
 out={}
 for j in range(3):
  for l in range(deg[j]+1):
   d=tuple(l if q==j else deg[q] for q in range(3))
   p=sum(d)+2
   out[p]=out.get(p,0)+2*comb(deg[j],l)*Dder(labels,j,d)
 return tuple((p,x) for p,x in out.items() if x)
def moment(p,labels):
 out={}
 for (a,b,c,k),v in s.Poly(p,*t,K).terms():
  for j,f in exact_moment_laurent((a,b,c),labels):
   value=s.re(v*i**(-j))*f
   if value: out[k-j]=out.get(k-j,0)+value
 return s.factor(sum(v*K**k for k,v in out.items()))
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))

from fractions import Fraction
from collections import defaultdict
N=12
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
N=14
Apow=powers(T,7)
a_minus=add(*(scale(Apow[k],s.binomial(s.Rational(1,2),k)) for k in range(1,8)))
phase=sh(scale(add(a_minus,{(2,2):-s.Rational(1,2)}),-1),-2)
N=12
exp=add(*(scale(a,1/s.factorial(k)) for k,a in enumerate(powers(phase,6))))
def inva(l):return add(*(scale(Apow[k],s.binomial(-s.Rational(l,2),k)) for k in range(7) if k<=N//2))
dxshift=add(scale({k:v for k,v in a_minus.items() if k[0]<=N},-i),{(2,0):-K*X})
dyshift={(1,1):s.Integer(1),(2,0):-K*Y}
xp=powers(dxshift,6);yp=powers(dyshift,12)
def taylor(H,ox,lim):
 return add(*(scale(mul(xp[a],yp[b]),eval0(s.diff(H,x,ox+a,y,b))/(s.factorial(a)*s.factorial(b))) for a in range(lim//2+1) for b in range(lim+1-2*a)))
def gauss(E,p):
 return s.expand(sum(v*(s.factorial2(q-1) if q else 1) for (n,q),v in E.items() if n==p and q%2==0))
q=x*x+y*y
def group(H):
 H0=taylor(H,0,12);Hx=taylor(H,1,10);Hxx=taylor(H,2,8)
 z=add(mul(inva(3),H0),sh(scale(mul(inva(3),Hx),2*i),2),sh(scale(mul(inva(4),H0),3),2),
  sh(scale(mul(inva(3),Hxx),-1),4),sh(scale(mul(inva(4),Hx),3*i),4),sh(scale(mul(inva(5),H0),3),4))
 data=mul(exp,z)
 return [gauss(data,p) for p in [4,6,8,10,12]]
def simple(a,b,d):
 global xp,yp,phase,exp
 Z=s.symbols('u',real=True);J=q+4;xx=a[0]*x+a[1]*y;yy=b[0]*x+b[1]*y
 Pa=(J+Z*a.dot(a))**2-4*Z*xx*xx;Pb=(J+Z*b.dot(b))**2-4*Z*yy*yy
 H=-8*(d[0]*x+d[1]*y)*((J+Z*a.dot(a))*yy+(J+Z*b.dot(b))*xx)/(Pa*Pb*(q+9))
 H0=H.subs(Z,0)
 oldxp,oldyp=xp,yp
 xp=powers({(2,2):-i/2,(4,4):i/8,(6,6):-i/16,(8,8):5*i/128},4);yp=powers({(1,1):s.Integer(1)},8)
 data=add(taylor(H0,0,8),sh(scale(taylor(s.diff(H,Z).subs(Z,0),0,4),K*K),4),{(8,0):K**4*eval0(s.diff(H,Z,2).subs(Z,0))/2})
 xp,yp=oldxp,oldyp
 ex0=add(*(scale(a,1/s.factorial(k)) for k,a in enumerate(powers({(2,4):s.Rational(1,8),(4,6):-s.Rational(1,16),(6,8):s.Rational(5,128),(8,10):-s.Rational(7,256)},4))))
 a0={(0,0):s.Integer(1),(2,2):-s.Rational(1,2),(4,4):s.Rational(3,8),(6,6):-s.Rational(5,16),(8,8):s.Rational(35,128)}
 g=mul(mul(ex0,a0),data)
 return [s.factor(8*gauss(g,p)) for p in [0,2,4,6,8]]
def value(X0,Y0):
 a=s.Matrix([s.Rational(5*X0+Y0,2),(X0-15*Y0)/(2*s.sqrt(3))]);b=s.Matrix([s.Rational(5*X0-Y0,2),(-X0-15*Y0)/(2*s.sqrt(3))]);d=s.Matrix([s.Rational(3*Y0,2),s.sqrt(3)*X0/2])
 n,j=a[0],b[0]
 outs=[]
 for vs,I,labels in [([a,b,-b],b,(n,j,-j)),([b,a,-a],a,(j,n,-n))]:
  H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
  c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
  ps=group(H)
  outs.append([moment(z.subs({X:c[0],Y:c[1],W:V}),labels) for z in ps])
 sm=simple(a,b,d)
 return outs,sm,[s.factor(sum(row[p] for row in outs)+sm[p]) for p in range(5)]
ans=[]
for X0,Y0 in [(1,3),(4,-2),(5,1)]:
 v=value(X0,Y0);print((X0,Y0),v,flush=True);ans.append(v[-1])
expect=[
-35*(675153969152*K**4+87797975040*K**2+1563705)/1990656,
-35*(19156959232*K**4+1591178240*K**2-173745)/82944,
-175*(433165697024*K**4-25197250560*K**2+521235)/1990656]
assert all(s.expand(row[4]-e)==0 for row,e in zip(ans,expect))
assert all(s.expand(sum(row[p] for row in ans))==0 for p in range(4))
total=s.factor(sum(row[4] for row in ans))
assert total==-s.Rational(1566924800,27)*K**4
assert s.simplify(s.im((1+3*s.I*s.sqrt(3))**6)/28**3-180*s.sqrt(3)/343)==0
A2=s.Rational(75,4); B2=s.Rational(1,4)
assert (3*A2-B2)*(A2-3*B2)==1008
print('hex nonzero sixth Watson coefficient',total)

