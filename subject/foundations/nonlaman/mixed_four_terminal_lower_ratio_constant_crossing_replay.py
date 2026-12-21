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





T=lambda q:s.factor(P*s.diff(q,x)+s.diff(P,x)*q/2)
R=A
xr=s.factor(s.solve(L,x)[0])
for h0 in [0,xr]:
 w=1/(x-h0)
 num=s.cancel((x-h0)*R).subs(x,h0)
 den=s.cancel((x-h0)*T(w)).subs(x,h0)
 R=s.cancel(R-s.cancel(num/den)*T(w))
R=s.Poly(R,x)
for j in range(R.degree(),1,-1):
 g0=s.Poly(T(x**(j-2)),x)
 R=s.Poly(s.cancel((R-R.nth(j)/g0.nth(j)*g0).as_expr()),x)
W=[s.factor(R.nth(j)) for j in range(2)]
print(W)
print('collision', [s.factor(w.subs(t,1)) for w in W])

A0=s.factor(W[0]*96*(t-bs)*(bs-1)/(bs+1)); B0=s.factor(W[1]*96*(t-bs)*(bs-1)/(bs+1))
v,w=s.symbols('v w'); a0=s.Rational(153,100); b0=s.Rational(77,50); t0=s.Rational(19,20)
def bern(poly,ul,ur):
 P=s.Poly(poly.subs({bs:a0+(b0-a0)*v,t:ul+(ur-ul)*w}),v,w);n,m=P.degree(v),P.degree(w)
 return [s.factor(sum(P.coeff_monomial(v**i*w**j)*s.binomial(k,i)*s.binomial(l,j)/s.binomial(n,i)/s.binomial(m,j) for i in range(k+1) for j in range(l+1))) for k in range(n+1) for l in range(m+1)]
for h in [s.Rational(1,2),s.Rational(61,100)]:
 print('early',h, max(bern(A0+h*B0,0,t0)))
D=s.expand(-s.diff(A0,t)*B0+A0*s.diff(B0,t))
print('late Bmax and slope>half min',max(bern(B0,t0,1)),min(bern(D-B0**2/2,t0,1)))
print('A B',A0,B0)

from fractions import Fraction as F
def mr(q,N=180):
 a=F(1);p=d=F(0)
 for n in range(N+1):
  d+=a;p+=a*F(2*n+1,2*n+2)
  a*=q*F(2*n+1,2*n+2)**2
 w=a/(1-q);return p/(d+w),(p+w)/d
def sign(b):
 a,c=mr((b+1)/(2*b));z=b/(b+1)
 return (1 if a>z else -1 if c<z else 0)




h,y,v,w=s.symbols('h y v w')
def bd(p,x,z,l,r,a,b):
 P=s.Poly(p.subs({x:l+(r-l)*v,z:a+(b-a)*w}),v,w)
 n,m=P.degree(v),P.degree(w)
 return [s.factor(sum(P.coeff_monomial(v**i*w**j)*s.binomial(k,i)*s.binomial(l,j)/s.binomial(n,i)/s.binomial(m,j) for i in range(k+1) for j in range(l+1))) for k in range(n+1) for l in range(m+1)]
V=s.factor((8*(1+t)*(bs-t)*D-(bs+1)*B0**2).subs({bs:1+h,t:1-h*y})/h**4)
for ym in [1,2,3,4]:
 print('deriv',ym, min(bd(V,h,y,0,s.Rational(2,5),0,ym)))
for eta in [s.Rational(1,2),1]:
 R=s.factor((A0+eta*B0).subs({bs:1+h,t:(1-3*h)*y}))
 print('remote',eta,min(bd(R,h,y,0,s.Rational(1,3),0,1)))
print('Bt',min(bd(-s.diff(B0,t),bs,t,1,s.Rational(7,5),0,1)))

P=s.factor(B0.subs({bs:1+h,t:(1-3*h)*y}))
print('remote B',min(bd(P,h,y,0,s.Rational(1,3),0,1)))
for eta in [s.Rational(1,2),1]:
 R=s.factor((A0+eta*B0).subs({bs:1+h,t:(1-3*h)*y}))
 print('sides',eta, s.factor(R.subs(y,0)),s.factor(R.subs(y,1)),s.factor(R.subs(h,s.Rational(1,3))))
print('collision m-r minimum',mr(F(6,7))[0]-F(7,12)>0)

assert min(bd(V,h,y,0,s.Rational(2,5),0,3))==640
br=bd(-s.diff(B0,t),bs,t,1,s.Rational(7,5),0,1)
assert min(br)>=0 and max(br)>0
for eta in [s.Rational(1,2),1]:
 R=s.factor((A0+eta*B0).subs({bs:1+h,t:(1-3*h)*y}))
 cs=bd(R,h,y,0,s.Rational(1,3),0,1)
 assert min(cs)>=0 and max(cs)>0
 assert R.subs(h,s.Rational(1,3))>0
 Rj=s.factor(R.subs(y,1)/h**2)
 assert min(bd(Rj,h,y,0,s.Rational(1,3),0,1))>0
P=s.factor(B0.subs({bs:1+h,t:(1-3*h)*y}))
cs=bd(P,h,y,0,s.Rational(1,3),0,1)
assert min(cs)>=0 and max(cs)>0
assert s.factor(B0.subs(t,0)-bs*(bs+1)*(7-bs))==0
assert s.factor(B0.subs(t,1)+4*(bs+1)*(bs-1)**2)==0
assert mr(F(6,7))[0]>F(7,12)
assert s.factor((A0+B0/2).subs(t,0)+3*bs*(bs+1)*(5*bs-7)/2)==0
assert s.factor((s.diff(A0,t)+s.diff(B0,t)/2+B0*(bs+1)/(16*bs)).subs({bs:s.Rational(7,5),t:0}))==-s.Rational(476,125)
assert s.factor(s.limit((A0+B0).subs({bs:1+h,t:1-h*y})/h**2,h,0)-4*(3*y-1)*(y+1))==0
print("full lower-ratio crossing and asymptotic checks passed")
