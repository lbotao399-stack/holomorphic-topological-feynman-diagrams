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
def bn(poly,xlo,xhi,tlo,thi):
 return min(c for z in bern1(poly,x,xlo,xhi) for c in bern1(z,t,tlo,thi))
def pn(expr):
 u,v=s.fraction(s.factor(expr))
 return u if v.subs({x:s.Rational(1,2),t:s.Rational(1,16)})>0 else -u
D=pn(-s.diff(Al,t)+Al*s.diff(Ll,t)/(2*Ll))


w=pn((Al.subs(t,0)+s.Rational(1,20))**2*Ll-Al**2)
for k in range(24):
 for j in range(4):
  assert bn(w,s.Rational(2,5)+s.Rational(3*k,120),s.Rational(2,5)+s.Rational(3*(k+1),120),s.Rational(j,32),s.Rational(j+1,32))>=0
u=s.Rational(2,5);M=s.Rational(229,100)
assert min(bern1(pn((-Bl).subs(x,u)),t,0,s.Rational(1,8)))>0
assert min(bern1(pn((Bl**2-M**2*x*(1-x)*Ll).subs(x,u)),t,0,s.Rational(1,8)))>0
p=S[0].subs(g)+1
a,b=s.Rational(43,100),s.Rational(61,100)
assert min(bn(p,a+(b-a)*k/16,a+(b-a)*(k+1)/16,0,1) for k in range(16))>0
Qb=s.Poly(Q[0].subs(g),x)
assert Qb.count_roots(0,1)==Qb.count_roots(a,b)==2
assert Qb.eval(0)>0 and Qb.eval(1)>0
Zb=Z.as_expr().subs(g)
for k in range(32):
 assert bn(Zb,s.Rational(k,32),s.Rational(k+1,32),s.Rational(1,8),1)>=0
ang=s.Rational(17,25)
sinupper=ang-ang**3/6+ang**5/120
assert sinupper**2<s.Rational(2,5) and s.Rational(22,7)-2*ang<s.Rational(9,5)
assert s.Rational(49,40)**2>s.Rational(3,2) and s.Rational(49,100)**2>s.Rational(6,25)
upper=s.Rational(3,2)*s.Rational(49,40)+s.Rational(25,128)*s.Rational(139,100)+s.Rational(9,100)-M
assert upper<-s.Rational(91,1000)
slope=1/(48*(1-b)**3*s.Rational(7,5)**2*s.Rational(2,5))
assert slope<s.Rational(9,20)
assert upper+(b-a)*slope<0
print("all-finite-pin at-most-one-sign-change certificate passed")

