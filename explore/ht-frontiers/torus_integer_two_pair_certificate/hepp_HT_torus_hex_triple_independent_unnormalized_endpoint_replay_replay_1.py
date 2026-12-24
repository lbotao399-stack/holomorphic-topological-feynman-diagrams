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
 return [gauss(data,p) for p in [2,4,6]]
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


def exact_pair(n,j,aa,bb,alpha,beta):
 a=s.Matrix([n,aa]); b=s.Matrix([j,bb])
 d=s.simplify(s.Matrix.vstack(a.T,b.T).inv()*s.Matrix([alpha,beta]))
 dp,ep=d
 outs=[]
 for vs,Ix,labels in [([a,b,-b],b,(n,j,-j)),([b,a,-a],a,(j,n,-n))]:
  H=-2*(dp*x+ep*y)*(Ix[0]*x+Ix[1]*y)/(q*(q+4))
  c=sum((z*w for z,w in zip(t,vs)),s.zeros(2,1));V=sum(z*w.dot(w) for z,w in zip(t,vs))-c.dot(c)
  ps=group(H)
  outs.append([moment(z.subs({X:c[0],Y:c[1],W:V}),labels) for z in ps])
 sm=s.Matrix([0,8*dp*(n+j)/27,(7*dp*(n+j)-8*ep*(aa+bb))/27])
 return tuple(s.simplify(sm[k]+sum(o[k] for o in outs)) for k in range(3))
A,B,dx,dy,m=s.symbols('A B dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()



def s2D(n,j,A,B,alpha,beta):
 def F(n,j,A,B):
  return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
 return s.cancel(2*(alpha*F(j,n,B,A)-beta*F(n,j,A,B))/(27*(j-n)**2*(A*j-B*n)))
def exact_D3(n,j,A,B,alpha,beta):
 D,E=s.simplify(s.Matrix([[n,A],[j,B]]).inv()*s.Matrix([alpha,beta]))
 y=sum(c*A**i*B**k*D**u*E**v*(n-j)**e*j**(5-i-k-e) for (i,k,u,v,e),c in terms)
 return s.cancel(-y/(108*(n-j)**4))
def expected(n,j,A,B,alpha,beta):
 n,j=s.Integer(n),s.Integer(j)
 # Source exchange only a computational operation with pairings kept in order.
 if n==0: return expected(j,n,B,A,beta,alpha)
 if n<0:return expected(-n,-j,-A,-B,alpha,beta)
 if abs(n)!=abs(j) and j!=0:
  return 0,s2D(n,j,A,B,alpha,beta),exact_D3(n,j,A,B,alpha,beta)
 N=n; a=A/N;b=B/N
 D,E=s.simplify(s.Matrix([[1,a],[j/N,b]]).inv()*s.Matrix([alpha,beta]))
 S=a+b;T=a-b
 if j==0:
  u=(9*a**2+6*a*b-15*b**2-19)*D+(9*a**3-9*a*a*b-9*a*b*b+33*a+9*b**3+9*b)*E
  YD=216*a**4-288*a**3*b-432*a*a*b*b+297*a*a+864*a*b**3-378*a*b-360*b**4+81*b*b+469
  YE=216*a**5-648*a**4*b+432*a**3*b*b+297*a**3+432*a*a*b**3-873*a*a*b-648*a*b**4+855*a*b*b-311*a+216*b**5-279*b**3-527*b
  return 0,2*u/27,-(YD*D+YE*E)/108
 if j==-n:
  return 0,S*(8*D*T+3*E*T*T+28*E)/18,-S*(144*D*T**3+216*D*T+54*E*T**4+9*E*T*T-1676*E)/432
 g=(-4*D+6*S*E)/9
 assert s.cancel(g)==0
 return 0,-40*S*E/9,-E*S*(N*N*K*K*(18*a*a+84*a*b+18*b*b+24)+193)/27
def test(n,j,A,B,alpha,beta):
 A=s.sympify(A);B=s.sympify(B)
 vv=exact_pair(s.Integer(n),s.Integer(j),A,B,alpha,beta)
 gg=expected(n,j,A,B,alpha,beta)
 assert all(s.simplify(x-y)==0 for x,y in zip(vv,gg)), (n,j,A,B,alpha,beta,vv,gg)
 return vv
h=s.sqrt(3)/2
for name,NN,J,U,V,alpha,beta in [
 ('ZDD-b',2,0,3,1,0,-1),
 ('ZOD-b',3,0,-1,1,0,-1),
 ('ZDO-a',2,0,-3,1,-1,0),
 ('ZDD-a',3,0,2,1,-1,0),
 ('ODD',2,-2,3,1,0,-1),
 ('EDD tuned',2,2,5,-11,0,-1)]:
 NN,J,U,V=map(s.Integer,(NN,J,U,V))
 vals=[test(NN,J,(U+NN/2)/h,(V+J/2)/h,alpha,beta),
       test(U,V,(-U/2-NN)/h,(-V/2-J)/h,alpha,beta),
       test(NN+U,J+V,(U-NN)/(2*h),(V-J)/(2*h),alpha,beta)]
 sums=tuple(s.simplify(sum(x[k] for x in vals)) for k in range(3))
 answers={'ZDD-b':(0,s.Rational(130,9),-s.Rational(4601,36)),
          'ZOD-b':(0,s.Rational(3146,243),-s.Rational(2213669,8748)),
          'ZDO-a':(0,-s.Rational(14,9),s.Rational(655,36)),
          'ZDD-a':(0,-s.Rational(9755,486),s.Rational(30977953,34992)),
          'ODD':(0,s.Rational(2362,243),-s.Rational(1642525,8748)),
          'EDD tuned':(0,s.Rational(4,9),-280*K*K/9-s.Rational(1,18))}
 assert all(s.simplify(x-y)==0 for x,y in zip(sums,answers[name]))
 print(name,'all axes checked; sum',sums,flush=True)
