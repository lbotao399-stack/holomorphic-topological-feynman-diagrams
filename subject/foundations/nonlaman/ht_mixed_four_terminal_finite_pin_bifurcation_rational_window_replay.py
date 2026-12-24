import sympy as s
from sympy.polys.rings import ring
r,Tau=s.symbols('r tau');K=s.QQ.frac_field(r,Tau);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.from_sympy
a=s.Rational(1);b=s.Rational(2);c=1/Tau;P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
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
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(s.Rational(af))*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]





from fractions import Fraction as F
from math import comb,factorial
x=s.symbols('x'); q=3*Tau/(1+2*Tau); ps=[2,2,1,0]
Qs=[s.Poly(s.cancel((1-2*Tau)*v.subs(r,1-x)*(1-q*x)**p),x) for v,p in zip(coeffs(0),ps)]
N=10**24
def iv(a):return a if isinstance(a,tuple) else (F(a),F(a))
def rnd(a):return F(a[0]*N//1,N),F(-(-a[1]*N//1),N)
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
 tt=(lo,hi);qq=div(mul(3,tt),add(1,mul(2,tt))); assert qq[1]<F(3,4)
 def pol(e):
  y=iv(0)
  for c in s.Poly(e,Tau).all_coeffs(): y=add(mul(y,tt),F(c))
  return y
 def rat(e):
  a,b=s.fraction(s.factor(e));return div(pol(a),pol(b))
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
    p=mul(c,F(2,3)**j)
    h=add(h,mul(p,mul(z**j,a)))
    d=add(d,mul(p,add(mul(j*z**(j-1) if j else 0,a),mul(z**j,b))))
  return h,add(d,neg(h))
 h2,g2=val(2);h4,g4=val(4)
 return g2,g4,add(h4,mul(-2,g4))

for q in range(483040,483065):
 lo,hi=F(q,10**6),F(q+1,10**6)
 a,b,c=ranges(lo,hi)
 assert a[0]>0>b[1] and c[1]<0,(q,a,b,c)
print("25 exact contiguous pin boxes passed on [0.483040,0.483065]")

