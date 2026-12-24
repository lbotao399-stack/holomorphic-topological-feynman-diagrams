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
assert max(bern(A0+B0/2,0,t0))<0
assert max(bern(A0+s.Rational(61,100)*B0,0,t0))<0
assert max(bern(B0,t0,1))<0 and min(bern(D-B0**2/2,t0,1))>0

D_b=s.expand(-s.diff(A0,bs)*B0+A0*s.diff(B0,bs))
def iv(a):return a if isinstance(a,tuple) else (F(a),F(a))
def mul(a,b):
 v=[u*v for u in iv(a) for v in iv(b)];return min(v),max(v)
def sub(a,b): a,b=iv(a),iv(b);return a[0]-b[1],a[1]-b[0]
def div(a,b):
 b=iv(b);assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def series(q,N=180):
 j=F(1);D=M=Dq=Mq=F(0)
 for n in range(N+1):
  k=j*F(2*n+1,2*n+2)
  D+=j;M+=k;Dq+=n*j/q;Mq+=n*k/q
  j*=q*F(2*n+1,2*n+2)**2
 T=j/(1-q);T1=j/q*((N+1)/(1-q)+q/(1-q)**2)
 return (D,M,Dq,Mq),(D+T,M+T,Dq+T1,Mq+T1)

from fractions import Fraction as F

from math import isqrt
aa=F(10536087890477,6871947673600); bb=F(5268043945239,3435973836800); BI=(aa,bb)
def add(a,b): return sub(a,mul(-1,b))
def divs(a,b):
 b=iv(b)
 return div(mul(-1,a),mul(-1,b)) if b[1]<0 else div(a,b)
def pe(P):
 z=iv(0)
 for c in s.Poly(P,bs).all_coeffs(): z=add(mul(z,BI),F(c))
 return z
def ra(R): 
 a,b=s.fraction(s.factor(R))
 return divs(pe(a),pe(b))
def sqr(a):
 a,b=iv(a);n=10**32
 assert a>0
 return F(isqrt((a*n*n)//1),n),F(isqrt((b*n*n)//1)+1,n)
def atanb(x,n=26):
 r=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
 z=r+(-1)**n*x**(2*n+1)/(2*n+1)
 return min(r,z),max(r,z)
pi=sub(mul(16,atanb(F(1,5))),mul(4,atanb(F(1,239))))
def ser(q,N=170):
 a=F(1); v=[F(0)]*6
 for n in range(N+1):
  c=a*F(2*n+1,2*n+2)
  for k,kc in enumerate([F(1),F(n)/q,F(n*(n-1))/q**2]):
   v[2*k]+=a*kc; v[2*k+1]+=c*kc
  a*=q*F(2*n+1,2*n+2)**2
 p=N+1; v0=a/(1-q)
 v1=a/q*(p/(1-q)+q/(1-q)**2)
 v2=a/q**2*(p*(p-1)/(1-q)+2*p*q/(1-q)**2+2*q*q/(1-q)**3)
 return v,[z+u for z,u in zip(v,[v0,v0,v1,v1,v2,v2])]
qmin=(bb+1)/(2*bb);qmax=(aa+1)/(2*aa)
Dh,Eh,Dq,Eq,Dqq,Eqq=tuple(zip(ser(qmin)[0],ser(qmax)[1]))
m=div(Eh,Dh)
mq=div(sub(Eq,mul(m,Dq)),Dh)
mqq=div(sub(sub(Eqq,mul(m,Dqq)),mul(2,mul(mq,Dq))),Dh)
Q=(bs+1)*t/(bs*(1+t))
R=-A0/B0
def deriv(z,*vars):return ra(s.diff(z,*vars).subs(t,1))
def F1(i):return sub(mul(mq,deriv(Q,i)),deriv(R,i))
def F2(i,j):
 return sub(add(mul(mqq,mul(deriv(Q,i),deriv(Q,j))),mul(mq,deriv(Q,i,j))),deriv(R,i,j))
Fb,Ft=F1(bs),F1(t)
Fbb,Fbt,Ftt=F2(bs,bs),F2(bs,t),F2(t,t)
gamma=divs(Ft,Fb)
eta=divs(mul(-1,add(sub(mul(Fbb,mul(gamma,gamma)),mul(2,mul(Fbt,gamma))),Ftt)),mul(2,Fb))
L0=ra(2*bs/(bs-1));sqrtL=sqr(L0);sqrtpi=sqr(pi)
P=div(mul(ra((bs+1)**2),Dh),mul(24,sqrtL))
D0=mul(P,mul(-1,Fb))
K1=div(mul(ra(bs*(bs-1)),sqrtL),mul(6,sqrtpi))
K2=div(mul(ra(bs**2-1),sqrtL),mul(96,sqrtpi))
for name,value in [('gamma',gamma),('eta',eta),('D',D0),('K1',K1),('K2',K2),('Fbb',Fbb),('Fbt',Fbt),('Ftt',Ftt)]:print(name,list(map(float,value)))

for expr,lo,hi in [
 (eta,'54.6687772493','54.6687772504'),
 (D0,'.03691152461560','.03691152461568'),
 (K1,'.18434622250870','.18434622250883'),
 (K2,'.01903639205849','.01903639205852')]:
 assert F(lo)<expr[0]<expr[1]<F(hi)
kappa=mul(D0,gamma)
v=div(K2,kappa); c3=mul(v,v)
assert F('.127374928452').__pow__(3)<c3[0]<c3[1]<F('.127374928454').__pow__(3)
print('second-order shift and actual-H constants rigorously certified')
