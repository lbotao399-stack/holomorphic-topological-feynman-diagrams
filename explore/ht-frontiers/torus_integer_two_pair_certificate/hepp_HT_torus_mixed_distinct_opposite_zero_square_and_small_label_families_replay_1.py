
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
ns,js,As,Bs,Ds,Es=s.symbols('n j A B D E')
X=tot.as_expr(ns,js,As,Bs,Ds,Es); L=LL.as_expr(ns,js,As,Bs,Ds,Es)
C2=s.cancel(X/L)
assert s.cancel(C2.subs({ns:2,js:1,As:0,Bs:s.Rational(1,4),Ds:0,Es:-4})-(s.Rational(394513,221184)-s.Rational(321601,82944)))==0
assert s.cancel(C2.subs({ns:2,js:1,As:0,Bs:s.Rational(1,4),Ds:1,Es:-4})-(s.Rational(3121457,373248)+s.Rational(48023933,2985984)-s.Rational(118,27)))==0
print('ready',len(s.Poly(s.fraction(C2)[0],ns,js,As,Bs,Ds,Es).terms()),flush=True)

import sympy as s
A,B=s.symbols('A B',real=True)
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]

dx,dy,m=s.symbols('dx dy m')
rp=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=s.Poly(rp,A,B,dx,dy,m).terms()


N,p,t,h,D,E=s.symbols('N p t h D E')
J=h*h+t*t-1
def red(f):
 a,b=s.fraction(s.cancel(f))
 return s.factor(s.cancel(s.rem(a,J,h)/s.rem(b,J,h)))
def f(n,j,A,B):
 return 15*j*A**3-(6*j+15*n)*A*A*B+(-9*j+6*n)*A*B*B+9*n*B**3+A*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+B*(33*j*j*n-42*j*n*n+9*n**3)
a=(t*p-N)/h;b=t/h
Dl=t*D+h*h*E;El=h*(-D+t*E)
alpha=p*Dl+a*El;beta=Dl+b*El
D2=2*(alpha*f(1,p,b,a)-beta*f(p,1,a,b))/(27*(1-p)**2*(a-b*p))
w=sum(v*a**i*b**k*Dl**u*El**v0*(p-1)**e for (i,k,u,v0,e),v in terms)
D3=-w/(108*(p-1)**4)
aa=(p-N*t)/(N*h);bb=1/(N*h)
def Z(f):return red(N*D*f[0].subs({A:aa,B:bb},simultaneous=True)+N*h*E*f[1].subs({A:aa,B:bb},simultaneous=True))
s2=red(D2+Z(f2));s3=red(D3+Z(f3))
def minor(u,v):return s.fraction(red(s.Matrix([u,v]).jacobian([D,E]).det()))[0]
x=minor(s2,s3)


zD=-(81*A**6-270*A**5*B+135*A**4*B**2+243*A**4+540*A**3*B**3-972*A**3*B-945*A**2*B**4-774*A**2*B**2+3075*A**2+594*A*B**5+1476*A*B**3+1122*A*B-135*B**6+27*B**4-669*B**2-1055)/486-(768*A*A+384*B*B+1280)/3888
zE=-(27*A**7-135*A**6*B+243*A**5*B**2+81*A**5-135*A**4*B**3-387*A**4*B-135*A**3*B**4+522*A**3*B**2-255*A**3+243*A**2*B**5-198*A**2*B**3-897*A**2*B-135*A*B**6-27*A*B**4+327*A*B**2+971*A+27*B**7+9*B**5+9*B**3+27*B)/162

c2=red(C2.subs({ns:p,js:1,As:a,Bs:b,Ds:Dl,Es:El},simultaneous=True)+N*N*Z([zD,zE]))
y=minor(s2,c2)
assert s.Poly(x,t).content()==16 and s.Poly(y,t).content()==4
x=s.Poly(x,t).primitive()[1].as_expr();y=s.Poly(y,t).primitive()[1].as_expr()
print('minors degrees',s.degree(x,t),s.degree(y,t),flush=True)
print('xconst',s.factor(x.subs(t,0)),flush=True)


Xc = -24*N*(N**2+p**2-1)*(N**2+(p-1)**2)*(3*N**4-2*N**2*(p-1)**2+3*(p-1)**4)
assert s.expand(x.subs(t,0)-Xc)==0
mods={-3:{12:3,74:7},-2:{10:11,74:29},2:{10:11,74:7},3:{12:3,74:19}}
for p0,md in mods.items():
 x0=x.subs(p,p0);y0=y.subs(p,p0)
 facs=s.factor_list(s.resultant(x0,y0,t),N)[1]
 seen=set()
 for f,k in facs:
  deg=s.degree(f,N)
  if deg==1:assert s.rem(N*(N*N-(p0-1)**2)*(N*N-(p0+1)**2),f,N)==0
  elif deg==2:assert s.Poly(f,N).monic().as_expr()==N*N+3
  else:
   pp=md[deg];seen.add(deg);assert all(f.subs(N,r)%pp for r in range(pp))
 assert seen==set(md)
 for n0 in sorted({abs(p0-1),abs(p0+1)}):
  g=s.gcd(s.Poly(x0.subs(N,n0),t),s.Poly(y0.subs(N,n0),t)).monic()
  assert g.count_roots(-s.Rational(1,2),s.Rational(1,2))==0
z=s.Poly(x.subs({N:1,p:2}),t)
assert z.count_roots(s.Rational(11,100),s.Rational(12,100))==1
print('D/Z square and four arbitrary-N signed label families verified')
