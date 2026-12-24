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



from math import comb
x=s.symbols('x');V=coeffs(0)
W0=[s.factor(z.subs(Tau,0).subs(r,1-x)) for z in V]
W1=[s.factor((s.diff(z,Tau).subs(Tau,0)+s.Rational(3,2)*(1+r)*z.subs(Tau,0)).subs(r,1-x)) for z in V]
print('W0',W0)
print('W1',W1)
def deriv(W,m):
 k=s.Poly(sum(W[j]*x**(m-j)*s.Rational(2,3)**j*s.prod(m-k for k in range(j)) for j in range(min(m,3)+1))/(m+1),x)
 return sum(c*s.Rational(comb(2*i,i),4**i) for (i,),c in k.terms())
print('d_xi', [deriv(W0,m) for m in range(3)])
print('d_tau d_xi', [deriv(W1,m) for m in range(3)])

from fractions import Fraction as F
g0,g1,g2=[F(deriv(W0,m)) for m in range(3)]
h0,h1,h2=[F(deriv(W1,m)) for m in range(3)]
assert (g0,g1,g2)==(F(197,768),F(211,1024),F(1835,12288))
assert (h0,h1,h2)==(F(633,1024),F(5145,16384),F(7735,49152))
assert (h1*g0-g1*h0)/(g0*g0)==-F(1767573,2483776)
assert h0*g2/(g1*g1)+g0*h2/(g1*g1)-2*g0*g2*h1/(g1**3)==F(253678345,676363032)


W3=[s.factor(6*s.series(z*s.sqrt((1+3*Tau*r/(1-Tau))/((1-Tau)*(1-2*Tau))),Tau,0,4).removeO().coeff(Tau,3).subs(r,1-x)) for z in V]
print('third weights',W3)
print('third moments',[deriv(W3,m) for m in range(3)])

assert [deriv(W3,m) for m in range(3)]==[s.Rational(440937,65536),s.Rational(1090719,524288),-s.Rational(185763,524288)]
X=s.symbols('X')
u=[s.factor(V[j].subs(r,1-x)/x**j*s.Rational(-2,3)**j) for j in range(4)]
assert [s.factor(q.subs(x,0)) for q in u]==[-s.Rational(4,3),s.Rational(8,3),0,0]
ans=0
expected=[
 X**2*(3780*X**3+5535*X**2-3726*X+407)/(96*(1-3*X)**s.Rational(3,2)),
 -X**2*(1512*X**3+351*X**2-738*X+167)/(48*(1-3*X)**s.Rational(3,2)),
 -X**2*(36*X**2-51*X+5)/(24*s.sqrt(1-3*X)),
 X**2*s.sqrt(1-3*X)/12,
]
for j,z in enumerate(u):
 n,d=s.fraction(z)
 assert max(i-k for (i,k),v in s.Poly(n,x,Tau).terms())<=2
 assert max(i-k for (i,k),v in s.Poly(d,x,Tau).terms())<=0
 assert s.Poly(d.subs(Tau,0),x).degree()==0 and d.subs(Tau,0)!=0
 top=s.factor(s.limit(Tau**2*z.subs(x,X/Tau),Tau,0)*s.sqrt(1-3*X))
 assert s.simplify(top-expected[j])==0
 for i in range(j):
  top=X*s.diff(top,X)+i*top
 ans+=top
target=-9*X**2*(36*X**2-30*X+7)/(32*(1-3*X)**s.Rational(5,2))
assert s.simplify(ans-target)==0
Y=s.symbols('Y')
assert s.expand((36*X**2-30*X+7).subs(X,(1-Y)/3))==1+2*Y+4*Y**2
print("all-order diagonal weight identity passed; all top coefficients strictly negative")

