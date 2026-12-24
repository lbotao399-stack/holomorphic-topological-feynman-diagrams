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


assert all(c<0 for c in bern1(Q[0].subs(x,s.Rational(1,2)),bs,1,s.Rational(38,25)))
assert certify(Q[1],s.Rational(3,2))==certify(Q[2],s.Rational(3,2))==[]
assert certify(s.diff(Q[0],bs)-1,s.Rational(3,2))==[]
assert certify(Q[0],s.Rational(153,100))==[]
assert s.factor(Q[0].subs(x,0)-32*bs**2*(bs-1))==0
assert s.factor(Q[0].subs(x,1)-15*(bs-1)**3)==0
assert s.factor(S[3]+2*x*(bs-1)*(bs+1)*(x-1)**2*(bs*x-2*bs+x)**3)==0
res=s.factor(s.resultant(Q[0],s.diff(Q[0],x),x))
R=19600*bs**8-14560*bs**7-69030*bs**6+47358*bs**5+70899*bs**4-48492*bs**3-21051*bs**2+12528*bs+1728
assert s.factor(res-442368*bs**2*(bs-1)**6*(bs+1)**4*(5*bs-3)*R)==0
assert R.subs(bs,s.Rational(153,100))!=0
lo=s.Rational(173757,113848);hi=s.Rational(295969,193923)
PR=s.Poly(R,bs); assert PR.count_roots(lo,hi)==PR.count_roots(s.Rational(38,25),s.Rational(153,100))==1
assert Z.as_expr().subs({bs:s.Rational(7631,5000),x:s.Rational(13,25),t:s.Rational(1,10**6)})<0
print("sharp threshold and attained finite counterexample passed",lo,hi)

