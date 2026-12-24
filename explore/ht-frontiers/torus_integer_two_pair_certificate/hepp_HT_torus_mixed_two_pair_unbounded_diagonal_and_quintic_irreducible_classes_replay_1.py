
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
print('content',s.factor(s.Poly(x,t).content()),s.factor(s.Poly(y,t).content()),flush=True)
x=s.Poly(x,t).primitive()[1].as_expr();y=s.Poly(y,t).primitive()[1].as_expr()
print('minors degrees',s.degree(x,t),s.degree(y,t),flush=True)
print('xconst',s.factor(x.subs(t,0)),flush=True)


for Nv,T0 in [(p-1,(t-1)**2),(p+1,t-1),(-p+1,(t+1)**2),(-p-1,t+1)]:
 X0=s.Poly(x.subs(N,Nv),t,domain=s.QQ[p]);Y0=s.Poly(y.subs(N,Nv),t,domain=s.QQ[p])
 xx=X0.exquo(s.Poly(T0,t,domain=s.QQ[p])).primitive()[1]
 yy=Y0.exquo(s.Poly(T0,t,domain=s.QQ[p])).primitive()[1]
 print('ray',Nv,'contents',s.factor(X0.content()),s.factor(Y0.content()),flush=True)
 res=s.factor_list(s.resultant(xx.as_expr(),yy.as_expr(),t),p)
 print('ray factors',[(s.degree(a,p),e) for a,e in res[1]],flush=True)
 for aa,e in res[1]:
  if s.degree(aa,p)<5:print(aa,e,flush=True);continue
  for pp in s.primerange(2,100):
   if all(aa.subs(p,v)%pp for v in range(pp)):
    print('rootless',s.degree(aa,p),pp,flush=True);break
  else:
   print('rational roots',s.polys.polytools.ground_roots(s.Poly(aa,p)),flush=True)

u0=s.symbols('u0')
for a0,T0 in [(p-1,(t-1)**2),(p+1,t-1),(-p+1,(t+1)**2),(-p-1,t+1)]:
 X0=s.Poly(x.subs(N,a0),t,domain=s.QQ[p]);Y0=s.Poly(y.subs(N,a0),t,domain=s.QQ[p])
 xx=X0.exquo(s.Poly(T0,t,domain=s.QQ[p])); yy=Y0.exquo(s.Poly(T0,t,domain=s.QQ[p]))
 for pol in [xx,yy]:
  assert s.Poly(s.factor(pol.content()),p).monic().as_expr() in [s.expand(p*(p-1)**8),s.expand(p*(p+1)**2)]
 xx=xx.primitive()[1]; yy=yy.primitive()[1]
 res=s.factor_list(s.resultant(xx.as_expr(),yy.as_expr(),t),p)[1]
 if a0 in [p-1,1-p]:
  ords=sorted(s.degree(f,p) for f,e in res);assert ords==[2,4]
  for f,e in res:
   if s.degree(f,p)==2:
    assert f==487*p*p-4*p-1473
   for si in [-1,1]:
    assert all(c>0 for c in s.Poly(s.expand(f.subs(p,si*(u0+2))),u0).all_coeffs())
 else:
  assert sorted(s.degree(f,p) for f,e in res)==[1,1,1,2,42]
  for f,e in res:
   dd=s.degree(f,p)
   if dd==1:assert s.rem(p*(p-1)*(p+1),f,p)==0
   if dd==2:assert s.Poly(f,p).monic().as_expr()==p*p+1
   if dd==42:assert all(f.subs(p,r)%7 for r in range(7))
print('D/Z diagonal rays N=|p±1|: exact quotient resultants exclude all integer |p|>=2')
