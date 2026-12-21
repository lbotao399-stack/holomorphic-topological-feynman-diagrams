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




x,sigma=s.symbols("x sigma")
V=coeffs(0)
L=(1+2*Tau-3*Tau*x)/(1-Tau);P=x*(1-x)*L
xr=(1+2*Tau)/(3*Tau)
R0=s.cancel(sum((s.Rational(-2,3)*sigma)**j*z.subs(r,1-x)*L for j,z in enumerate(V)))
def T(q,ev):
 return s.cancel(P*s.diff(q,x)+(s.diff(P,x)/2-ev*P)*q)
def reduce(R,ev):
 R=s.cancel(R)
 residue=s.cancel((x-xr)*R).subs(x,xr)
 q=1/(x-xr)
 t=T(q,ev)
 assert s.denom(s.cancel((x-xr)*R)).has(x)==False
 coeff=s.cancel((x-xr)*t).subs(x,xr)
 R=s.Poly(s.cancel(R-s.cancel(residue/coeff)*t),x)
 for d in range(R.degree(),2,-1):
  q=x**(d-3); t=s.Poly(T(q,ev),x)
  R=R-R.nth(d)/t.nth(d)*t
 return [s.factor(R.nth(i)) for i in range(3)]

def determinant(ev):
 R=R0; rows=[]
 for i in range(3):
  rows.append(reduce(R.subs(sigma,ev),ev))
  R=s.cancel(s.diff(R,sigma)-x*R)
 return s.factor(s.Matrix(rows).det())
N1=7335920*Tau**7-21265776*Tau**6+16478024*Tau**5-3281224*Tau**4-1245853*Tau**3+685049*Tau**2-123711*Tau+9971
N2=88726384*Tau**7-176565072*Tau**6+125820568*Tau**5-29717000*Tau**4-7524749*Tau**3+5692771*Tau**2-1139238*Tau+76636
for point,den,num in [(1,7962624,N1),(2,31850496,N2)]:
 assert s.cancel(determinant(point)-(2*Tau+1)*num/(den*Tau**4*(Tau-1)*(2*Tau-1)**3))==0
assert s.gcd(N1,N2)==1
print("two exact cyclic determinants and gcd passed")
x=s.symbols("x")
L=(1+2*Tau-3*Tau*x)/(1-Tau);P=x*(1-x)*L
xr=(1+2*Tau)/(3*Tau)
R=s.cancel(sum(s.factorial(j)*s.Rational(-2,3)**j*z.subs(r,1-x)/x**j*L/x for j,z in enumerate(V)))
def T(q): return s.cancel(P*s.diff(q,x)+s.diff(P,x)/2*q)
for a in [0,xr]:
 q=1/(x-a); t=T(q)
 residue=s.cancel((x-a)*R).subs(x,a)
 coeff=s.cancel((x-a)*t).subs(x,a)
 R=s.cancel(R-s.cancel(residue/coeff)*t)
R=s.Poly(R,x)
for d in range(R.degree(),1,-1):
 q=x**(d-2); t=s.Poly(T(q),x)
 R=s.Poly(s.cancel((R-R.nth(d)/t.nth(d)*t).as_expr()),x)
print('C0',s.factor(R.nth(0)))
print('C1',s.factor(R.nth(1)))

assert s.cancel(R.nth(0)+(28*Tau**2+36*Tau-21)/(32*(Tau-1)*(2*Tau-1)))==0
assert s.cancel(R.nth(1)-(32*Tau**2+26*Tau-15)/(32*(Tau-1)*(2*Tau-1)))==0
from fractions import Fraction as F
def t_interval(t,N=200):
 q=3*t/(1+2*t)
 a=F(1); D=F(0); M=F(0)
 for n in range(N+1):
  D+=a
  M+=a*F(2*n+1,2*n+2)
  a*=q*F(2*n+1,2*n+2)**2
 tail=a/(1-q)
 return M/(D+tail),(M+tail)/D
def sign(t):
 l,h=t_interval(t)
 r=(28*t*t+36*t-21)/(32*t*t+26*t-15)
 return 1 if l>r else (-1 if h<r else 0)
lo,hi=F(47,100),F(1,2)
assert sign(lo)==1 and sign(hi)==-1
for _ in range(43):
 x=(lo+hi)/2;k=sign(x)
 assert k
 if k>0:lo=x
 else:hi=x
print(lo,hi,float(lo),float(hi))

assert lo==F(21244827022013,43980465111040)
assert hi==F(424896540440263,879609302220800)

