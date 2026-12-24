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
from fractions import Fraction as F
from math import comb,factorial
q=(bs+1)*t/(bs*(1+t)); ps=[2,2,1,0]; ZZ=(F(7,5),F(1400001,10**6))
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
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

b0=F(7,5); bb=s.Rational(7,5)
Qs=[s.Poly(U.as_expr().subs(bs,bb),x) for U in Qs]
qqs=q.subs(bs,bb)
def sub(a,b):return add(a,neg(b))
def pw(a,n):
 w=iv(1)
 for _ in range(n):w=mul(w,a)
 return w
def rat(e,tt):
 a,b=s.fraction(s.factor(e))
 def pol(e):
  y=iv(0)
  for c in s.Poly(e,t).all_coeffs():y=add(mul(y,tt),F(c))
  return y
 return div(pol(a),pol(b))
mu=[F(comb(2*i,i),4**i) for i in range(240)]
def evals(tt,zz):
 Q=rat(qqs,tt);qt=rat(s.diff(qqs,t),tt);assert Q[1]<F(51,100)
 E=[iv(1)]
 for n in range(1,102):E.append(div(mul(E[-1],zz),n))
 err=4*max(map(abs,E[-1])); E=E[:-1]
 out=[iv(0) for i in range(5)]
 for j,(p,U) in enumerate(zip(ps,Qs)):
  for dt in (0,1):
   arr=[iv(0) for k in range(125)]
   for ep in range(dt+1):
    # d/dt of (1-q*x)^(1/2-p) is x q_t (p-1/2)(1-q*x)^(-1/2-p)
    coef=mul(qt,F(p)-F(1,2)) if ep else iv(1)
    ans=[iv(1)]
    for n in range(100):ans.append(mul(ans[-1],mul(Q,(F(p+ep)-F(1,2)+n)/(n+1))))
    rem=4*max(map(abs,ans[-1]))
    W=[add((-rem,rem),sumiv([mul(a,mu[k+n+ep]) for n,a in enumerate(ans[:-1])])) for k in range(125)]
    for k in range(U.degree()+1):
     ck=mul(coef,rat(s.diff(U.nth(k),t,dt-ep),tt))
     for dz in range(3-dt):
      val=iv(0)
      for l in range(min(j,dz)+1):
       integ=add((-err,err),sumiv([div(mul(en,W[k+n+dz-l]),n+j+dz-l+1) for n,en in enumerate(E)]))
       val=add(val,mul(integ,mul(comb(dz,l)*F(factorial(j),factorial(j-l)),pw(zz,j-l))))
      idx=[0,1,2][dz] if not dt else 3+dz
      out[idx]=add(out[idx],mul(ck,val))
 return out
def sumiv(seq):
 x=iv(0)
 for y in seq:x=add(x,y)
 return x
t0=F('0.40823574');z0=F('-5.20996899');R=F(1,10**8)
f=evals(iv(t0),iv(z0));D=evals((t0-R,t0+R),(z0-R,z0+R))
print([[float(a),float(b)] for a,b in f]);print([[float(a),float(b)] for a,b in D])

P0=((38,0),(-655,3781))
J=((D[3],D[1]),(D[4],D[2]))
for i in range(2):
 row=[sub(int(i==j),sumiv([mul(P0[i][k],J[k][j]) for k in range(2)])) for j in range(2)]
 print('row',list(map(float,[max(map(abs,a)) for a in row])))
 assert sum(max(map(abs,a)) for a in row)<F(3,5)
 correction=sumiv([mul(P0[i][k],f[k]) for k in range(2)])
 assert max(map(abs,correction))<2*R/5
assert D[2][0]>F(24,100000) and D[3][0]>F(26,1000)
print('exact certified transverse finite double root')
