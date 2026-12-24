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



h,y=s.symbols('h y')
W=s.Poly(s.expand(Z.as_expr().subs({bs:1+h,t:1-h*y})),h)
print('Z0',s.factor(W.nth(0)),'Z1',s.factor(W.nth(1)),'Z2-at-x0',s.factor(W.nth(2).subs(x,0)))

assert W.nth(0)==0
assert s.factor(W.nth(1)-32*x*(x-1)**5*(3*y-1))==0
assert s.factor(W.nth(2).subs(x,0)-128*y)==0
print("exact joint negative-phase density derivative orders passed")

D0=96*(bs-1)*(x-1)**3*((bs+1)*t*x-bs*t-bs)**2
assert s.factor(s.limit(D0.subs({bs:1+h,t:1-h*y,x:0})/h,h,0))==-384
Gam3=s.sqrt(s.pi)/2;Gam5=3*s.sqrt(s.pi)/4
assert s.factor((Gam5/18)/(Gam3*2/9))==s.Rational(3,8)
print("exact C=0 remote negative-phase layer coefficients passed")

w=s.symbols('w',positive=True)
AI=s.sqrt(s.Rational(2,3))/(9*s.sqrt(s.pi))
BI=s.sqrt(s.Rational(2,3))/(24*s.sqrt(s.pi))
f=-AI/s.sqrt(w)+BI/w**s.Rational(3,2)
wc=s.Rational(9,8);Lam=8/(81*s.sqrt(3*s.pi))
D0=s.sqrt(s.Rational(3,2))/(6*s.pi)
assert s.simplify(s.diff(f,w).subs(w,wc))==0
assert s.simplify(f.subs(w,wc)+Lam)==0
assert s.diff(f,w,2).subs(w,wc)>0
assert s.simplify(Lam/D0-16*s.sqrt(2*s.pi)/81)==0
print("exact remote finite saddle layer constants passed")
