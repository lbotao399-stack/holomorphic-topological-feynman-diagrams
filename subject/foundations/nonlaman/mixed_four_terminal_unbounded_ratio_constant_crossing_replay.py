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


D_b=s.expand(-s.diff(A0,bs)*B0+A0*s.diff(B0,bs))
def ubcoef(P,base,left,right):
 v,w=s.symbols('v w')
 Q=s.Poly(P.subs({bs:base+v,t:left+(right-left)*w}),v,w);n,m=Q.degree(v),Q.degree(w)
 return [s.factor(sum(Q.coeff_monomial(v**i*w**j)*s.binomial(l,j)/s.binomial(m,j) for j in range(l+1))) for i in range(n+1) for l in range(m+1)]

base=s.Rational(3,2);tl=s.Rational(4,5)
for p in [-s.diff(B0,t),D-B0**2/2,D_b]:
 print(min(ubcoef(p,base,tl,1)))
print(mr(F(7,17))[0]>F(53,100),[float(x) for x in mr(F(7,17))])
qmax=(F(3,2)+1)/(2*F(3,2))
qtmax=(F(3,2)+1)/(F(3,2)*(1+F(4,5))**2)
print('mprime upper',qtmax/(8*(1-qmax)),mr(qmax)[1]<F(61,100))
def sl(v):
 lo,hi=mr(v/(1+v));r=(v*v+10*v-7)/(1+v)**2
 return 1 if lo>r else (-1 if hi<r else 0)
lo,hi=F(4,5),F(1)
for _ in range(35):
 m=(lo+hi)/2;k=sl(m);assert k
 if k>0:lo=m
 else:hi=m
print(lo,hi,float(lo),float(hi))

for e,p in [(s.Rational(18,5),-s.diff(B0,t)),(s.Rational(113,8),D-B0**2/2),(1,D_b)]:
 assert min(ubcoef(p,base,tl,1))==e
assert mr(F(7,17))[0]>F(53,100) and mr(qmax)[1]<F(61,100)
assert qtmax<4*(1-qmax)
for left,right,m0 in [(0,s.Rational(1,2),s.Rational(1,2)),(s.Rational(1,2),s.Rational(7,10),s.Rational(1,2)),(s.Rational(7,10),s.Rational(4,5),s.Rational(53,100))]:
 assert min(ubcoef(-A0-m0*B0,base,left,right))>0
 assert min(ubcoef(-A0-s.Rational(61,100)*B0,base,left,right))>0
assert sl(F(4,5))==1 and sl(F(1))==-1
assert lo==F(3480218811,4294967296)
assert hi==F(139208752441,171798691840)
print("unbounded b>=3/2 exact sign geometry and asymptotic endpoint passed")
