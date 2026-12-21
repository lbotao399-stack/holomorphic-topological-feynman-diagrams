import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L
vv=[s.factor(s.cancel((1-t)*V[j].subs(r,1-x)*(2/(1+bs))**j*L/x**(j+1))) for j in range(4)]
d=lambda q:s.factor(s.diff(q,x)-q*s.diff(P,x)/(2*P))
A=s.factor(sum((-1)**j*s.factorial(j)*vv[j] for j in range(4)))
B=s.factor(x*(vv[1]-4*vv[2]+18*vv[3])+x*x*(-d(vv[2])+9*d(vv[3]))+x**3*d(d(vv[3])))
print("prek",flush=True)
D=s.factor(d(B)-A)
num,den=s.fraction(D)
print("den",den,flush=True)
Z=s.Poly(num,x,t)
print("degrees",Z.degree(x),Z.degree(t),flush=True)







from math import isqrt
from fractions import Fraction as F
bp=s.Rational(11,10);tp=s.Rational(93,100);fix={bs:bp,t:tp}
Scale=10**22
def iv(a): 
 a=F(a);return a*Scale//1,-(-a*Scale//1)
def add(a,b):return a[0]+b[0],a[1]+b[1]
def mul(a,b):
 v=[i*j for i in a for j in b];return min(v)//Scale,-(-max(v)//Scale)
def div(a,b):
 if b[1]<0:return div((-a[1],-a[0]),(-b[1],-b[0]))
 assert b[0]>0
 return min(i*Scale//j for i in a for j in b),max(-(-i*Scale//j) for i in a for j in b)
def sqr(a):
 assert a[0]>=0
 return isqrt(a[0]*Scale),isqrt(a[1]*Scale)+1
def poly(co,X):
 v=iv(0)
 for a in co:v=add(mul(v,X),a)
 return v
def ratmaker(expr):
 a,b=s.fraction(s.factor(expr.subs(fix)))
 aa,bb=([iv(c) for c in s.Poly(z,x).all_coeffs()] for z in [a,b])
 return lambda X:div(poly(aa,X),poly(bb,X))
Ar,Br,Lr=map(ratmaker,[A,B,L])
one=iv(1)
def minus(a,b):return add(a,(-b[1],-b[0]))
def rho(u,N=2048):
 u=iv(u);zu=sqr(minus(one,u)); p=iv(0)
 for j in range(N):
  z=mul(zu,(F(j,N)*Scale//1,-(-F(j+1,N)*Scale//1)))
  X=minus(one,mul(z,z))
  p=add(p,div(mul(iv(2),Ar(X)),sqr(mul(X,Lr(X)))))
 integral=mul(mul(p,iv(F(1,N))),zu)
 return add(integral,div(Br(u),sqr(mul(mul(u,minus(one,u)),Lr(u)))))
qpoints=[F(1,2),F(9,10),F(96,100)]
Q={u:rho(u) for u in qpoints}
for u,v in Q.items(): print(u,[a/Scale for a in v],flush=True)

Z0=Z.as_expr().subs(fix)
print('derivative signs',float(Z0.subs(x,s.Rational(9,10))),float(Z0.subs(x,s.Rational(91,100))))
Den=96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2
for v in [s.Rational(1,4),s.Rational(1,3),s.Rational(1,2)]:
 W=s.Poly(s.expand((v*v*Den**2*P-Z.as_expr()**2).subs(fix)),x)
 z=s.symbols('z')
 R=s.Poly(W.as_expr().subs(x,s.Rational(9,10)+z/100),z);n=R.degree()
 print('slope bound',v,min(sum(R.nth(i)*s.binomial(j,i)/s.binomial(n,i) for i in range(j+1)) for j in range(n+1))>0)

assert Q[F(1,2)][1]<-Scale//500
assert Q[F(9,10)][0]>Scale*34//1000 and Q[F(9,10)][1]<Scale*36//1000
assert Q[F(96,100)][1]<0
assert Z0.subs(x,s.Rational(9,10))<0<Z0.subs(x,s.Rational(91,100))
W=s.Poly(s.expand(((s.Rational(1,4))**2*Den**2*P-Z.as_expr()**2).subs(fix)),x)
R=s.Poly(W.as_expr().subs(x,s.Rational(9,10)+z/100),z);n=R.degree()
assert min(sum(R.nth(i)*s.binomial(j,i)/s.binomial(n,i) for i in range(j+1)) for j in range(n+1))>0
assert F(36,1000)+F(1,4)*F(1,100)<F(1,25)
print("two density signs and uniform positive-height bound passed")
