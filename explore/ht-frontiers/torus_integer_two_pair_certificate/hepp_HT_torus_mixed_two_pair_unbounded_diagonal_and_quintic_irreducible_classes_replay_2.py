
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

ooD=-(A-B)*(A+B)*(3*(A-B)**4+12*(A-B)**2-112*A*B+528)/108-8*(A-B)*(A+B)/81
ooE=-(A+B)*(27*(A-B)**6+180*(A-B)**4-288*A*B*(A-B)**2-3024*(A-B)**2-6528*A*B+13120)/2592
# Compare expanded raw coefficient; the chosen decompositions can be audited independently.

R0,V0=s.symbols('R0 V0')
C=lambda f:s.cancel(f.subs({N:1,p:(R0+V0)/2,q:(R0-V0)/2},simultaneous=True))
H=1-t*t
x=s.factor(C(x))
f2=s.factor(C(s2));f3=s.factor(C(s3))
PP=(R0+V0)/2;QQ=(R0-V0)/2
# Clear at most H^3 from the C2 phase coefficient before summing.
rC,dC=s.fraction(C2)
assert not dC.has(As,Bs,Ds,Es)
num=0
for (ni,ji,ai,bi,di,ei),coeff in s.Poly(rC,ns,js,As,Bs,Ds,Es).terms():
 assert (ei-ai-bi)%2==0 and 3+(ei-ai-bi)//2>=0
 num += coeff*PP**ni*QQ**ji*(t*PP-1)**ai*(t*QQ+1)**bi*(t*D+H*E)**di*(-D+t*E)**ei*H**(3+(ei-ai-bi)//2)
OD=s.factor(dC.subs({ns:PP,js:QQ},simultaneous=True))
nz=0
for j,z in enumerate([ooD,ooE]):
 for (ai,bi),coeff in s.Poly(z,A,B).terms():
  assert (j-ai-bi)%2==0 and 3+(j-ai-bi)//2>=0
  nz+=coeff*(PP-t)**ai*(QQ+t)**bi*H**(3+(j-ai-bi)//2)*(D if j==0 else E)
Y=s.expand(num+OD*nz)
print('C2 numerator ready',len(s.Poly(Y,R0,V0,t,D,E).terms()),flush=True)
a=s.fraction(f2)[0]
z=s.factor(s.expand(s.diff(a,D)*s.diff(Y,E)-s.diff(a,E)*s.diff(Y,D)))
print('y factored degrees R,V,t:',[s.degree(z,g) for g in [R0,V0,t]],flush=True)
print('y factors:',[(s.degree(v,R0),s.degree(v,V0),s.degree(v,t),n) for v,n in s.factor_list(z,[R0,V0,t])[1]],flush=True)
w=s.factor_list(z,[R0,V0,t])[1][-1][0]

xp=s.Poly((-x/R0**2).expand(),t,domain=s.QQ.frac_field(V0))
assert xp.degree()==5 and s.factor(xp.LC())==1664*V0**4
factors=s.factor_list(z,[R0,V0,t])[1]
for fac,mult in factors:
 if s.degree(fac,R0)!=2:
  assert fac in [t-1,t+1,R0,V0] or -fac in [t-1,t+1,R0,V0]
ww=[fac for fac,mult in factors if s.degree(fac,R0)==2]
assert len(ww)==1
aa,zero,bb=s.Poly(ww[0],R0).all_coeffs();assert zero==0
fa=s.Poly(aa,t,domain=s.QQ.frac_field(V0)).rem(xp)
fb=s.Poly(bb,t,domain=s.QQ.frac_field(V0)).rem(xp)
for p00 in [fa,fb]:
 for cc in p00.all_coeffs():
  d0=s.Poly(s.fraction(s.cancel(cc))[1],V0)
  assert len(d0.terms())==1
num=[]
for i,j in [(0,1),(0,2)]:
 z0=s.Poly(s.fraction(s.cancel(fa.nth(i)*fb.nth(j)-fa.nth(j)*fb.nth(i)))[0],V0)
 num.append(z0)
assert s.gcd(*num).monic().as_expr()==1
for prime,vals in [(7,[3,4]),(11,[1,10]),(17,[6,11]),(19,[5,9,10,14])]:
 for v0 in vals:
  ff=s.Poly(xp.as_expr().subs(V0,v0),t,modulus=prime)
  assert ff.degree()==5 and ff.is_irreducible
  for r0 in range(prime):
   assert s.gcd(ff,s.Poly(ww[0].subs({R0:r0,V0:v0}),t,modulus=prime)).degree()==0
print('independent top rows modulo the quintic, and explicit irreducible-label residues verified')
