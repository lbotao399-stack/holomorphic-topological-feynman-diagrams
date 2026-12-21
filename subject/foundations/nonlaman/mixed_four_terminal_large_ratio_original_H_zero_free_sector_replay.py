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



N=[s.factor(s.limit(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j/bs**2),bs,s.oo)) for j,v in enumerate(V)]
print(N)
from fractions import Fraction as F
from math import comb,factorial
hz=s.symbols('hz'); q=(1+hz)*t/(1+t); ps=[2,2,1,0]; ZZ=(F(0),F(1,10000))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x).subs(bs,1/hz)*(2*hz/(1+hz))**j*hz*hz*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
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
def ranges(lo,hi):
 tt=(lo,hi);qq=rnd((lo/(1+lo),(1+ZZ[1])*hi/(1+hi))); assert qq[1]<F(3,4)
 def pol(e):
  y=iv(0)
  for c in s.Poly(e,t).all_coeffs():
   w=iv(0)
   for d in s.Poly(c,hz).all_coeffs():w=add(mul(w,ZZ),F(d))
   y=add(mul(y,tt),w)
  return y
 def rat(e):
  a,b=s.fraction(s.factor(e));return div(pol(a),pol(b))
 # Certify C<0: A+B m >= A+(61/100)B > 0 since B<0.
 A0=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
 B0=-bs**3*t*t-2*bs**3*t-bs**3-12*bs**2*t*t+10*bs**2*t+6*bs**2+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
 assert rat(s.cancel(hz**3*B0.subs(bs,1/hz)))[1]<0
 assert rat(s.cancel(hz**3*(A0+s.Rational(61,100)*B0).subs(bs,1/hz)))[0]>0
 moments=[F(comb(2*i,i),4**i) for i in range(150)]
 W=[]
 for p,U in zip(ps,Qs):
  cs=[]; a=iv(1)
  for n in range(81):
   cs.append(a);a=mul(a,mul((F(p)-F(1,2)+n)/(n+1),qq))
  er=5*max(map(abs,a)); arr=[]
  for k in range(51):
   z=(-er,er)
   for n,c in enumerate(cs): z=add(z,mul(c,moments[k+n]))
   arr.append(z)
  W.append((arr,[rat(U.nth(i)) for i in range(U.degree()+1)]))
 def val(z):
  h=d=iv(0); e=[F(z)**i/factorial(i) for i in range(39)]; er=16*e[38]
  for j,(arr,cs) in enumerate(W):
   for k,c in enumerate(cs):
    a=b=(-er,er)
    for n,k0 in enumerate(e[:38]):
     a=add(a,mul(k0/(n+j+1),arr[k+n]))
     b=add(b,mul(k0/(n+j+2),arr[k+n+1]))
    p=c
    h=add(h,mul(p,mul(z**j,a)))
    d=add(d,mul(p,add(mul(j*z**(j-1) if j else 0,a),mul(z**j,b))))
  return h,add(d,neg(h))
 h0,g0=val(0);h2,g2=val(2)
 return g0,g2,add(h0,mul(2,g0))




a,b,c=ranges(F(8999,10000),F(9001,10000))
assert a[0]>F(23,10000) and b[1]<-F(15,1000) and c[1]<-F(2,1000)
print("entire finite large-ratio box certified",[list(map(float,z)) for z in (a,b,c)])
