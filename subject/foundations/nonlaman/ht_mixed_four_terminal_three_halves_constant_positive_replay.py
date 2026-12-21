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



S=[s.factor(sum(Z.coeff_monomial(x**i*t**j)*x**i*s.binomial(k,j)/s.binomial(3,j) for i in range(7) for j in range(k+1))) for k in range(4)]

def bern1(poly,z,lo=0,hi=1):
 h=s.symbols('h'); V=s.Poly(poly.subs(z,lo+(hi-lo)*h),h);l=V.degree()
 return [s.factor(sum(V.nth(k)*s.binomial(j,k)/s.binomial(l,k) for k in range(j+1))) for j in range(l+1)]
fac=[bs**2,-2*bs*(bs*x-2*bs+x)/3,(bs*x-2*bs+x)**2/3]
Q=[s.cancel(S[i]/fac[i]) for i in range(3)]
def certify(expr,b0,delta=None,n=8):
 v=s.symbols('v');q=s.Poly(s.expand(expr.subs(bs,b0+v)),v)
 out=[]
 for k in range(n):
  A=bern1(q.as_expr(),x,s.Rational(k,n),s.Rational(k+1,n))
  if delta is None:
   if any(any(c<0 for c in s.Poly(a,v).all_coeffs()) for a in A):out.append(k)
  else:
   if any(any(c<0 for c in bern1(a,v,0,delta)) for a in A):out.append(k)
 return out




g={bs:s.Rational(3,2)}
Al=s.factor(A.subs(g)); Bl=s.factor(B.subs(g)); Ll=s.factor(L.subs(g))

T=lambda q:s.factor(P.subs(g)*s.diff(q,x)+s.diff(P.subs(g),x)*q/2)
R=Al
xr=s.factor(s.solve(Ll,x)[0])
for h0 in [0,xr]:
 w=1/(x-h0)
 num=s.cancel((x-h0)*R).subs(x,h0)
 den=s.cancel((x-h0)*T(w)).subs(x,h0)
 R=s.cancel(R-s.cancel(num/den)*T(w))
R=s.Poly(R,x)
for j in range(R.degree(),1,-1):
 q=s.Poly(T(x**(j-2)),x)
 R=s.Poly(s.cancel((R-R.nth(j)/q.nth(j)*q).as_expr()),x)
print([s.factor(R.nth(j)) for j in range(2)])

Apoly=3*(13*t*t+26*t-35); Bpoly=(t-11)*(17*t-15)
assert s.factor(R.nth(0)-5*Apoly/(384*(2*t-3)))==0
assert s.factor(R.nth(1)-5*Bpoly/(384*(2*t-3)))==0
from fractions import Fraction as F
def ratio_box(t,N=150):
 q=5*t/(3*(1+t))
 a=F(1);d=n=F(0)
 for k in range(N+1):
  d+=a;n+=a*F(2*k+1,2*k+2)
  a*=q*F(2*k+1,2*k+2)**2
 e=a/(1-q)
 return n/(d+e),(n+e)/d
r0=ratio_box(F(15,17));r1=ratio_box(F(19,20))
assert r0[1]<F(3,5)<r1[0]
P3=s.expand(Apoly+3*Bpoly/5)
P2=s.expand(Apoly+Bpoly/2)
assert s.diff(P3,t,2)>0 and s.diff(P2,t,2)>0
assert max(P3.subs(t,0),P3.subs(t,s.Rational(15,17)))<0
assert max(P2.subs(t,s.Rational(15,17)),P2.subs(t,s.Rational(19,20)))<0
assert P3.subs(t,s.Rational(19,20))<0 and P3.subs(t,1)==0
print("C positive throughout the finite pin interval",list(map(float,r0)),list(map(float,r1)))

