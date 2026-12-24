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








from fractions import Fraction as F
from math import comb,factorial
ROUND=10**24
def iv(a):return a if isinstance(a,tuple) else (F(a),F(a))
def rnd(a):return F(a[0]*ROUND//1,ROUND),F(-(-a[1]*ROUND//1),ROUND)
def add(a,b):
 a,b=iv(a),iv(b);return rnd((a[0]+b[0],a[1]+b[1]))
def mul(a,b):
 v=[i*j for i in iv(a) for j in iv(b)];return rnd((min(v),max(v)))
def neg(a): a=iv(a);return -a[1],-a[0]
def div(a,b):
 b=iv(b)
 if b[1]<0:return div(neg(a),neg(b))
 assert b[0]>0
 return mul(a,(1/b[1],1/b[0]))

bb=s.Rational(11,10); tt=s.Rational(93,100); q=(bs+1)*t/(bs*(1+t))
q0=F(q.subs({bs:bb,t:tt})); print("q0",q0)
assert q0*F(643,642)<F(19,20)
ps=[2,2,1,0]
QQ=[s.Poly(s.cancel(((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p).subs({bs:bb,t:tt})),x) for j,(v,p) in enumerate(zip(V,ps))]
mom=[F(comb(2*i,i),4**i) for i in range(425)]
W=[]
for p in set(ps):
 cs=[]; a=F(1)
 for n in range(321):
  cs.append(a); a*=q0*(F(p)-F(1,2)+n)/(n+1)
 er=20*abs(a); ar=[]
 for k in range(94):
  z=(-er,er)
  for n,c in enumerate(cs):z=add(z,mul(c,mom[k+n]))
  ar.append(z)
 W.append((p,ar))
W=dict(W)
def val(xi):
 H=[iv(0) for _ in range(3)]
 e=[F(xi)**n/factorial(n) for n in range(82)]
 # (1-q)^(-3/2)<64
 er=128*abs(e[81])
 for j,(p,pol) in enumerate(zip(ps,QQ)):
  for k in range(pol.degree()+1):
   for d in range(3):
    for ell in range(min(d,j)+1):
     a=(-er,er);m=d-ell
     for n,c in enumerate(e[:81]):a=add(a,mul(c/F(n+j+m+1),W[p][k+n+m]))
     fac=F(pol.nth(k))*comb(d,ell)*(factorial(j)//factorial(j-ell))*xi**(j-ell)
     H[d]=add(H[d],mul(fac,a))
 return H
h0=val(0)[0];h,h1,h2=val(8)
gp=add(h1,neg(h));gpp=add(h2,add(mul(-2,h1),h))
A0=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
B0=-bs**3*t*t-2*bs**3*t-bs**3-12*bs**2*t*t+10*bs**2*t+6*bs**2+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
Dd=Ee=F(0);a=F(1)
for n in range(321):
 Dd+=a; Ee+=a*F(2*n+1,2*n+2)
 a*=q0*F(2*n+1,2*n+2)**2
M=(Ee/(Dd+a/(1-q0)),(Ee+a/(1-q0))/Dd)
Cs=add(F(A0.subs({bs:bb,t:tt})),mul(F(B0.subs({bs:bb,t:tt})),M))
print('H0,Gp8,Gpp8,Cpoly',[list(map(float,z)) for z in [h0,gp,gpp,Cs]])

assert h0[0]>F(16,10000) and gp[1]<-F(21,100) and gpp[0]>F(4,1000)
assert Cs[0]>F(2,1000)
assert (bb*(1+tt)/(bb-tt))>s.Rational(49,4)
a=sum(F(8)**n/factorial(n) for n in range(40));tail=F(8)**40/factorial(40)
assert a+2*tail<3000
assert F(21,100)*F(7,2)/3000>F(24,100000)>F(1,4800)
print("exact actual-source impulse barrier passed")
