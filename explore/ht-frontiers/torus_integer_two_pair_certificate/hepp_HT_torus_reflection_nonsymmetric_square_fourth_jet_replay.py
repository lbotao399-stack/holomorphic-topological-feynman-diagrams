
import sympy as s
from math import factorial as F,comb
K=s.symbols('K',nonzero=True,real=True);x,y=s.symbols('x y');i=s.I;t=s.symbols('t:3',real=True)
def Dder(labels,j,k):
 a,b=[l for l in range(3) if l!=j]
 return (-1)**k[j]*sum(s.Rational(comb(k[j],u)*F(k[a]+u)*F(k[b]+k[j]-u),1)/(labels[j]-labels[a])**(k[a]+u+1)/(labels[j]-labels[b])**(k[b]+k[j]-u+1) for u in range(k[j]+1))
def moment(p,labels):
 total=0
 for j in range(3):
  for d,c in s.Poly(s.expand(p.subs(t[j],t[j]+1)),*t).terms():
   degree=sum(d)+2
   c=s.re(c*i**(-degree))
   if c:total+=2*c*Dder(labels,j,d)/K**degree
 return s.factor(total)
eval0=lambda p:s.factor(p.subs({x:-i,y:0}))

from fractions import Fraction
from collections import defaultdict
N=8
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
N=10
Apow=powers(T,5)
a_minus=add(*(scale(Apow[k],s.binomial(s.Rational(1,2),k)) for k in range(1,6)))
phase=sh(scale(add(a_minus,{(2,2):-s.Rational(1,2)}),-1),-2)
N=8
exp=add(*(scale(a,1/s.factorial(k)) for k,a in enumerate(powers(phase,4))))
def inva(l):return add(*(scale(Apow[k],s.binomial(-s.Rational(l,2),k)) for k in range(5) if k<=N//2))
dxshift=add(scale({k:v for k,v in a_minus.items() if k[0]<=N},-i),{(2,0):-K*X})
dyshift={(1,1):s.Integer(1),(2,0):-K*Y}
xp=powers(dxshift,4);yp=powers(dyshift,8)
def taylor(H,ox,lim):
 return add(*(scale(mul(xp[a],yp[b]),eval0(s.diff(H,x,ox+a,y,b))/(s.factorial(a)*s.factorial(b))) for a in range(lim//2+1) for b in range(lim+1-2*a)))
def gauss(E,p):
 return s.expand(sum(v*(s.factorial2(q-1) if q else 1) for (n,q),v in E.items() if n==p and q%2==0))
q=x*x+y*y
def group(H):
 H0=taylor(H,0,8);Hx=taylor(H,1,6);Hxx=taylor(H,2,4)
 z=add(mul(inva(3),H0),sh(scale(mul(inva(3),Hx),2*i),2),sh(scale(mul(inva(4),H0),3),2),
  sh(scale(mul(inva(3),Hxx),-1),4),sh(scale(mul(inva(4),Hx),3*i),4),sh(scale(mul(inva(5),H0),3),4))
 data=mul(exp,z)
 return [gauss(data,p) for p in [4,6,8]]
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
def value(X0,Y0):
 a=s.Matrix([4*X0+Y0,-4*Y0+X0]);b=s.Matrix([4*X0-Y0,-4*Y0-X0]);d=s.Matrix([Y0,X0])
 n,j=a[0],b[0]
 outs=[]
 for vs,I,labels in [([a,b,-b],b,(n,j,-j)),([b,a,-a],a,(j,n,-n))]:
  H=-2*(d[0]*x+d[1]*y)*(I[0]*x+I[1]*y)/(q*(q+4))
  c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
  ps=group(H)
  outs.append([moment(z.subs({X:c[0],Y:c[1],W:V}),labels) for z in ps])
 sm=simple(a,b,d)
 return outs,sm,[s.factor(sum(row[p] for row in outs)+sm[p]) for p in range(3)]
ans=[]
for X0,Y0 in [(1,2),(2,-1)]:
 v=value(X0,Y0);print((X0,Y0),v,flush=True);ans.append(v[-1])
assert ans[0][0]==-s.Rational(1664,27) and ans[1][0]==s.Rational(1664,27)
assert ans[0][1]==-s.Rational(1040,9) and ans[1][1]==s.Rational(1040,9)
assert s.expand(ans[0][2]+35*(43904*K*K+351)/243)==0
assert s.expand(ans[1][2]+5*(807808*K*K-2457)/243)==0
assert s.expand(ans[0][2]+ans[1][2]+619520*K*K/27)==0
print('exact fourth Watson coefficient and lower-jet controls passed')

