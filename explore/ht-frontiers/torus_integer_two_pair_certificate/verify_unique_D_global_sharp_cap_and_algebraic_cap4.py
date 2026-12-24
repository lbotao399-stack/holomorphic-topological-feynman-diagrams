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

import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
from math import comb
R,n,j,A,B,D,E=ring('n,j,A,B,D,E',QQ)
k=4
F=[n-j,n+j,2*n,2*j]
LL=s.prod(a**5 for a in F)
def src(c):
 z=1 if c>0 else -1
 return tuple(z*x for x in ((n,A) if abs(c)==1 else (j,B)))
def dot(a,b):return sum(x*y for x,y in zip(src(a),src(b)))
def invq(q0,q1,q2,k=4):
 q0=QQ(q0);o=[R.one/q0]
 for i in range(1,k+1):
  o.append((-q1*o[i-1]-(q2*o[i-2] if i>=2 else 0))/q0)
 return o
def conv(a,b):
 o=[R.zero]*(k+1)
 for i,x in enumerate(a):
  for j,y in enumerate(b[:k+1-i]):o[i+j]+=x*y
 return o
def ix(u):
 for i,f in enumerate(F):
  if u==f:return i,1
  if u==-f:return i,-1
 raise ValueError(u)
def hd(a,I):
 n0=src(a)[0];i0=src(I)[0];ma=dot(a,a);ad=D*n0+E*src(a)[1]
 return conv(conv(conv([2*D,2*ad],[i0,dot(a,I)]),invq(-1,-2*n0,-ma)),invq(3,-2*n0,-ma))
tot=R.zero
for g,I in [([1,2,-2],2),([2,1,-1],1)]:
 for a in g:
  u,v=[c for c in g if c!=a]
  r,s0=ix(src(a)[0]-src(u)[0]); l,s1=ix(src(a)[0]-src(v)[0])
  d0=(dot(a,a)+dot(u,u)-2*dot(a,u))/2
  d1=(dot(a,a)+dot(v,v)-2*dot(a,v))/2
  H=hd(a,I)
  for i in range(5):
   for j0 in range(5-i):
    ex=[5]*4;ex[r]-=i+1;ex[l]-=j0+1
    tot+=-2*H[4-i-j0]*(-d0)**i*(-d1)**j0*s0**(i+1)*s1**(j0+1)*s.prod(F[z]**ex[z] for z in range(4))
m_a=n*n+A*A;m_b=j*j+B*B
sm=-8*D*(3*(n+j)*((6*m_a+4*n*n)+(6*m_b+4*j*j))/729-(m_a*j+m_b*n)/81)
tot+=sm*LL
ns,js,As,Bs,Ds,Es=s.symbols('n j A B D E',real=True)
X=tot.as_expr(ns,js,As,Bs,Ds,Es); L=LL.as_expr(ns,js,As,Bs,Ds,Es)
C2=s.cancel(X/L)
assert s.cancel(C2.subs({ns:2,js:1,As:0,Bs:s.Rational(1,4),Ds:0,Es:-4})-(s.Rational(394513,221184)-s.Rational(321601,82944)))==0
print('ready',len(s.Poly(s.fraction(C2)[0],ns,js,As,Bs,Ds,Es).terms()),flush=True)

import sympy as s
A,B=s.symbols('A B')
dx,dy,m=s.symbols('dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()

n,j,p,q,t,H,D,E=s.symbols('n j p q t H D E')
def f(n,j,A,B,H):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+H*(A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3))
def rows(n,j,a,b,d,e,H):
 x=n*d+a*e; y=j*d+b*e
 g2=2*(x*f(j,n,b,a,H)-y*f(n,j,a,b,H))
 g3=-sum(c*a**i*b**k*d**u*e**v*(n-j)**w*j**(5-i-k-w)*H**(2+(v-i-k)//2) for (i,k,u,v,w),c in terms)
 return g2,g3

r,v=s.symbols('r v')
def more(p0):
 j0=1; p0=s.sympify(p0)
 f,g=rows(p0,j0,A,B,D,E,1)
 a=s.cancel(f/(27*(1-p0)**2*(A-p0*B)))
 b=s.cancel(g/(108*(1-p0)**4))
 c=CD0.subs({ns:p0,js:1,As:A,Bs:B,Ds:D,Es:E})
 d=C2.subs({ns:p0,js:1,As:A,Bs:B,Ds:D,Es:E})
 def det(F,G):
  Q=s.cancel((s.diff(F,D)*s.diff(G,E)-s.diff(F,E)*s.diff(G,D))/B)
  W=s.Poly(s.cancel(Q.subs(A,r*B)),B)
  assert all(i%2==0 for (i,),q in W.terms())
  return s.factor(sum(q*v**(i//2) for (i,),q in W.terms()))
 return [det(a,o) for o in [b,c,d]]

k0=s.symbols('k0',real=True);F,C0d,C2d=more(k0)
print('C determinant degrees',[(s.degree(t,v),s.degree(t,r),s.degree(s.fraction(t)[0],k0)) for t in [F,C0d,C2d]],flush=True)
Z=[]
f=s.fraction(F)[0]
a,b,c=s.Poly(f,v).all_coeffs()
for Q in [C0d,C2d]:
 rem=s.rem(Q,F,v);n,den=s.fraction(s.factor(rem))
 print('remainder denom factors',s.factor(den),flush=True)
 L,M=s.Poly(n,v).all_coeffs()
 T=s.factor(a*M*M-b*M*L+c*L*L)
 print('phase resultant factors',[(s.degree(q,r),s.degree(q,k0),e) for q,e in s.factor_list(T,r,k0)[1]],flush=True)
 Z.append(T)
G=s.factor(s.gcd(*Z));print('GLOBAL shared projections',G,flush=True)

Ar,Br=[s.cancel(x/G) for x in Z]
print('remaining A',s.factor(Ar),flush=True)
print('remaining B factors',[(s.degree(x,r),s.degree(x,k0),e) for x,e in s.factor_list(Br,r,k0)[1]],flush=True)
T=s.factor(s.resultant(Ar,Br,r))
print('n elimination factors',[(str(x) if s.degree(x,k0)<=5 else s.degree(x,k0),e) for x,e in s.factor_list(T,k0)[1]],flush=True)

p0=k0
ra=(13-3*p0)/(13*p0-3);rc=(181*p0+299)/(299*p0+181)
W=(13*p0*p0-16*p0-1)*r*r+(16*p0*p0-24*p0+16)*r-p0*p0-16*p0+13
lin=13*p0*r+3*p0-3*r-13
expected=(p0-1)**3*(p0+1)*(r-1)**2*lin*W
assert s.cancel(G/expected).free_symbols==set()
assert s.factor(W.subs(r,-1)+4*(p0+1)**2)==0
assert s.factor(W.subs(r,1)-28*(p0-1)**2)==0
assert s.factor(W.subs(r,ra)+676*(p0-1)**2*(p0+1)**2/(13*p0-3)**2)==0
assert s.factor(W.subs(r,rc)-1202396*(p0-1)**2*(p0+1)**2/(299*p0+181)**2)==0
P=(117*p0*p0+8*p0+43)*r*r-(8*p0*p0+320*p0+8)*r+43*p0*p0+8*p0+117
assert s.factor(s.discriminant(P,r))==-20060*(p0-1)**2*(p0+1)**2
Fscript=-27*(r-1)**3*(r+1)*lin*v**2-6*(p0-1)*(r-1)*P*v-(p0-1)**3*(p0+1)*((299*p0+181)*r-(181*p0+299))
assert s.factor(F/Fscript+16/(729*(p0-1)**4))==0
bs=[2721*p0**4-10660*p0**3+14854*p0**2-10660*p0+2721,
12923965861*p0**4-129502929348*p0**3-448764797570*p0**2-129502929348*p0+12923965861,
20379894020163*p0**4-33090436053692*p0**3-4435252344142*p0**2-33090436053692*p0+20379894020163,
2689248148253024778527*p0**4+2202664031581136527332*p0**3+4523862404402057159162*p0**2+2202664031581136527332*p0+2689248148253024778527]
assert s.cancel(T/((p0+1)**32*(p0-1)**40*s.prod(bs))).free_symbols==set()
for P0,q0 in zip(bs,[5,5,17,13]):
 pp0=s.Poly(P0,p0,modulus=q0)
 assert pp0.degree()==4 and all(pp0.eval(j)%q0 for j in range(q0))
print('rational exceptions excluded; physical shared-curve projection excluded by branch signs')
