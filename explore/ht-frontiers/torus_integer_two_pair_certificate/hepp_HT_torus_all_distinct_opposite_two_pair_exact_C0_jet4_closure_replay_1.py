
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ_I
from math import factorial as fact,comb
from functools import lru_cache
from collections import defaultdict
RG,X,Y,W,K=ring('X,Y,W,K',QQ_I)
F=QQ_I
I=F.imag_unit
N=10
RS,p,S,Z,t1,t2,t3=ring('p,S,Z,t1,t2,t3',QQ_I)
RP,pp,ss,zz=ring('p,S,Z',QQ_I)
D=11
factors=[pp,pp-1,pp+1]
L=(pp*(pp-1)*(pp+1))**D
def con(v):return {(0,0):RG(v)} if v else {}
def add(*args):
 z={}
 for a in args:
  for k,v in a.items():z[k]=z.get(k,RG.zero)+v
 return {k:v for k,v in z.items() if v}
def mul(a,b):
 z={}
 for (j,k),v in a.items():
  for (l,m),w in b.items():
   if j+l<=N:z[j+l,k+m]=z.get((j+l,k+m),RG.zero)+v*w
 return {k:v for k,v in z.items() if v}
def scale(a,b):return {k:v*b for k,v in a.items() if v*b}
def sh(a,shift):return {(p+shift,q):v for (p,q),v in a.items() if 0<=p+shift<=N}
def powers(a,maxn):
 arr=[con(1)]
 for j in range(maxn):arr.append(mul(arr[-1],a))
 return arr
T={(2,2):RG.one,(4,0):K*K*W}
N=12
Apow=powers(T,6)
a_minus=add(*(scale(Apow[k],F.convert(s.binomial(s.Rational(1,2),k))) for k in range(1,7)))
phase=sh(scale(add(a_minus,{(2,2):RG(-F.convert(s.Rational(1,2)))}),-1),-2)
N=10
exp=add(*(scale(a,F.convert(s.Rational(1,fact(k)))) for k,a in enumerate(powers(phase,5))))
def inva(l):return add(*(scale(Apow[k],F.convert(s.binomial(-s.Rational(l,2),k))) for k in range(6)))
dxshift=add(scale({k:v for k,v in a_minus.items() if k[0]<=N},-I),{(2,0):-K*X})
dyshift={(1,1):RG.one,(2,0):-K*Y}
xp=powers(dxshift,5);yp=powers(dyshift,10)
RX,dx,dy=ring('dx,dy',QQ_I)
dq=-2*I*dx+dx*dx+dy*dy
def trunc(p,k):return RX.from_dict({(a,b):v for (a,b),v in p.items() if 2*a+b<=k})
def approx_inv(const,k):
 out=RX.one/F(const); t=out
 for r in range(1,k//2+1):
  t=trunc(-t*dq/F(const),k);out+=t
 return out
# Extra dx degree needed for derivative terms (d/dx has weight 2).
invQ=approx_inv(-1,14)*approx_inv(3,14)
def genH(sig):
 a,b=sig
 uv=[-I+dx,dy]
 base=trunc(-2*uv[a]*uv[b]*invQ,14)
 def evalpoly(poly,lim):
  return add(*(scale(mul(xp[a],yp[b]),v) for (a,b),v in poly.items() if 2*a+b<=lim))
 H0=evalpoly(base,10);Hx=evalpoly(base.diff(dx),8);Hxx=evalpoly(base.diff(dx).diff(dx),6)
 z=add(mul(inva(3),H0),sh(scale(mul(inva(3),Hx),2*I),2),sh(scale(mul(inva(4),H0),3),2),
  sh(scale(mul(inva(3),Hxx),-1),4),sh(scale(mul(inva(4),Hx),3*I),4),sh(scale(mul(inva(5),H0),3),4))
 f=mul(exp,z)
 def out(j):
  p=RG.zero
  for (k,l),v in f.items():
   if k==2*j and l%2==0:p+=v*int(s.factorial2(l-1) if l else 1)
  return p
 return [out(j) for j in [4]]
gm=[genH(s) for s in [(0,0),(0,1),(1,1)]]
print('done generic integrands',[[len(z) for z in row] for row in gm],flush=True)

RT,n,j,A,B,D,E,t1,t2,t3=ring('n,j,A,B,D,E,t1,t2,t3',QQ_I)
RQ,nn,jj,aa,bb,dd,ee=ring('n,j,A,B,D,E',QQ_I)
proj0=[nn-jj,nn+jj,2*nn,2*jj];dep=10
Lden=s.prod(x**dep for x in proj0)
def subterm(gm,cx,cy,V,d,Ix):
 xp=[cx**i for i in range(6)];yp=[cy**i for i in range(6)];vp=[V**i for i in range(6)]
 out={}
 for gp,lf in zip(gm,[d[0]*Ix[0],d[0]*Ix[1]+d[1]*Ix[0],d[1]*Ix[1]]):
  for (x,y,w,k),a0 in gp.items():
   out[k]=out.get(k,RT.zero)+a0*xp[x]*yp[y]*vp[w]*lf
 return out
def elabel(v):
 for i,x in enumerate(proj0):
  if v==x:return i,1
  if v==-x:return i,-1
 raise ValueError(v)
@lru_cache(None)
def quo(i,j,a,b):
 ex=[dep]*4;ex[i]-=a;ex[j]-=b;assert min(ex)>=0
 return s.prod(proj0[r]**ex[r] for r in range(4))
@lru_cache(None)
def moment_num(DEG,k,labels):
 out=RQ.zero; order=k-2
 for j in range(3):
  z=order-(sum(DEG)-DEG[j])
  if not 0<=z<=DEG[j]:continue
  i,l=[m for m in range(3) if m!=j]
  i0,s0=elabel(labels[j]-labels[i]);i1,s1=elabel(labels[j]-labels[l])
  for r in range(z+1):
   d0=DEG[i]+r;d1=DEG[l]+z-r
   c=2*comb(DEG[j],z)*(-1)**z*comb(z,r)*fact(d0)*fact(d1)*s0**(d0+1)*s1**(d1+1)
   out+=c*quo(i0,i1,d0+1,d1+1)
 return out
def eval_mom(Q,labels):
 out=RQ.zero
 for k,p in Q.items():
  if k<2:continue
  i0=I**(-k);sub={}
  for mon,v in p.items():
   val=(i0*v).x
   if not val:continue
   deg=mon[-3:]; ext=mon[:-3]
   f=sub.setdefault(deg,{})
   f[ext]=f.get(ext,F.zero)+F.convert(val)
  for deg,q0 in sub.items():
   poly=RQ.from_dict(q0)
   if poly:out+=poly*moment_num(deg,k,labels)
 return out
a=(n,A);b=(j,B);d=(D,E)
dots=lambda a,b:sum(x*y for x,y in zip(a,b))
neg=lambda a:tuple(-x for x in a)
s4=RQ.zero
for ar,src0,labels in [([a,b,neg(b)],b,(nn,jj,-jj)),([b,a,neg(a)],a,(jj,nn,-nn))]:
 cx=sum(z*c[0] for z,c in zip([t1,t2,t3],ar))
 cy=sum(z*c[1] for z,c in zip([t1,t2,t3],ar))
 W0=sum(z*dots(c,c) for z,c in zip([t1,t2,t3],ar))-cx*cx-cy*cy
 q0=subterm([row[0] for row in gm],cx,cy,W0,d,src0)
 v0=eval_mom(q0,labels);print('distinct C0 group numerator terms',len(v0),flush=True);s4+=v0
#
s4+=F.convert(s.Rational(8,27))*(F.convert(s.Rational(9,128))*dd*(nn+jj)+F.convert(s.Rational(3,8))*(dd*(nn+jj)-ee*(aa+bb)))*Lden
ns,js,As,Bs,Ds,Es=s.symbols('n j A B D E',real=True)
CD0=s.cancel(s4.as_expr(ns,js,As,Bs,Ds,Es)/Lden.as_expr(ns,js,As,Bs,Ds,Es))
print('CD0 reduced numerator terms',len(s.Poly(s.fraction(CD0)[0],ns,js,As,Bs,Ds,Es).terms()),flush=True)
rv,v=s.symbols('r v')
vv=(30-171*rv)/(3*(rv-1)*(5*rv+3)*(rv-2))
Z=s.factor(CD0.subs({ns:2,js:1,As:rv*v,Bs:v,Ds:rv/(2-rv),Es:-2/((2-rv)*v)},simultaneous=True).subs(v**2,vv))
assert s.cancel(Z+(3869605*rv**5-7596720*rv**4+3891669*rv**3+357826*rv**2-590532*rv+82488)/(9*(rv-2)**3*(5*rv+3)**2))==0
print('distinct general C0 direct weighted residue verified against exact index-seven fixture')

FrozenCD0=CD0

import sympy as s
A,B=s.symbols('A B',real=True)
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]

dx,dy,m=s.symbols('dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()


N,p,q,t,h,D,E=s.symbols('N p q t h D E')
J=h*h+t*t-1
def red(f):
 a,b=s.fraction(s.cancel(f))
 return s.factor(s.cancel(s.rem(a,J,h)/s.rem(b,J,h)))
def f(n,j,A,B):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
a=(t*p-N)/h;b=(t*q+N)/h
Dl=t*D+h*h*E;El=h*(-D+t*E)
alpha=p*Dl+a*El;beta=q*Dl+b*El
D2=2*(alpha*f(q,p,b,a)-beta*f(p,q,a,b))/(27*(q-p)**2*(a*q-b*p))
w=sum(v*a**i*b**k*Dl**u*El**v0*(p-q)**e*q**(5-i-k-e) for (i,k,u,v0,e),v in terms)
D3=-w/(108*(p-q)**4)

aa=(p-N*t)/(N*h);bb=(q+N*t)/(N*h)
u=aa+bb;v=aa-bb
s2=red(D2+u*(8*N*D*v+3*N*h*E*v*v+28*N*h*E)/18)
s3=red(D3-u*(144*N*D*v**3+216*N*D*v+54*N*h*E*v**4+9*N*h*E*v*v-1676*N*h*E)/432)
def minor(u,v):return s.fraction(red(s.Matrix([u,v]).jacobian([D,E]).det()))[0]
x=minor(s2,s3)

R0,V0=s.symbols('R0 V0')
C=lambda f:s.cancel(f.subs({N:1,p:(R0+V0)/2,q:(R0-V0)/2},simultaneous=True))
H=1-t*t; x=s.factor(C(x));f2=s.factor(C(s2));PP=(R0+V0)/2;QQ=(R0-V0)/2
OO0D=5*(A-B)*(A+B)*(8*(A-B)**4+36*(A-B)**2+23)/96
OO0E=(A+B)*(360*(A-B)**6+1140*(A-B)**4-1125*(A-B)**2+2236)/2304
rC,dC=s.fraction(FrozenCD0);assert not dC.has(As,Bs,Ds,Es)
num=0
for (ni,ji,ai,bi,di,ei),coeff in s.Poly(rC,ns,js,As,Bs,Ds,Es).terms():
 assert (ei-ai-bi)%2==0 and 3+(ei-ai-bi)//2>=0
 num += coeff*PP**ni*QQ**ji*(t*PP-1)**ai*(t*QQ+1)**bi*(t*D+H*E)**di*(-D+t*E)**ei*H**(3+(ei-ai-bi)//2)
OD=s.factor(dC.subs({ns:PP,js:QQ},simultaneous=True))
nz=0
for j,z in enumerate([OO0D,OO0E]):
 for (ai,bi),coeff in s.Poly(z,A,B).terms():
  assert (j-ai-bi)%2==0 and 3+(j-ai-bi)//2>=0
  nz+=coeff*(PP-t)**ai*(QQ+t)**bi*H**(3+(j-ai-bi)//2)*(D if j==0 else E)
Y=s.expand(num+OD*nz)
print('C0 numerator ready',len(s.Poly(Y,R0,V0,t,D,E).terms()),flush=True)
a=s.fraction(f2)[0]
z0=s.factor(s.expand(s.diff(a,D)*s.diff(Y,E)-s.diff(a,E)*s.diff(Y,D)))
print('C0 det factors',[(s.degree(v,R0),s.degree(v,V0),s.degree(v,t),n) for v,n in s.factor_list(z0,[R0,V0,t])[1]],flush=True)

F=s.factor_list(z0,[R0,V0,t])[1]
for q0,mult in F:
 if s.degree(q0,t)<=1: assert q0 in [t-1,t+1,R0,V0] or -q0 in [t-1,t+1,R0,V0]
assert [(s.degree(q0,R0),s.degree(q0,V0),s.degree(q0,t),m) for q0,m in F]==[(0,0,1,1),(0,0,1,1),(0,12,7,1),(0,1,0,2),(1,0,0,2)]
z=[q0 for q0,m in F if s.degree(q0,t)==7][0]
fX=s.Poly(s.cancel(-x/R0**2),t)
assert fX.degree()==5 and fX.LC()==1664*V0**4
assert s.cancel(fX.nth(0)-24*V0*(V0*V0+4)*(3*V0**4-8*V0*V0+48))==0
resultant=s.resultant(fX.as_expr(),z,t)
F=s.factor_list(resultant,V0)[1]
assert sorted((s.degree(f,V0),e) for f,e in F)==[(1,1),(1,1),(1,8),(1,8),(1,27),(2,1),(2,1),(6,1),(34,1)]
for f,e in F:
 deg=s.degree(f,V0)
 if deg==1:assert s.rem(V0*(V0*V0-4)*(169*V0*V0-36),f,V0)==0
 elif deg==2:assert s.Poly(f,V0).monic().as_expr() in [V0*V0+4,V0*V0-s.Rational(4,13)]
 else:
  prime={6:11,34:19}[deg]
  assert s.Poly(f,V0).LC()%prime and all(f.subs(V0,a)%prime for a in range(prime))
for vv in [2,-2,s.Rational(6,13),-s.Rational(6,13)]:
 G=s.gcd(s.Poly(fX.as_expr().subs(V0,vv),t),s.Poly(z.subs(V0,vv),t)).monic()
 assert G.count_roots(-s.Rational(1,2),s.Rational(1,2))==0
print('full D/O: exact C0 determinant and all rational specialization exceptions verified')
