
import sympy as s
A,B=s.symbols('A B',real=True)
f2=[(9*A*A+6*A*B-15*B*B-19)*s.Rational(2,27),(9*A**3-9*A*A*B-9*A*B*B+33*A+9*B**3+9*B)*s.Rational(2,27)]
f3=[-(216*A**4-288*A**3*B-432*A*A*B*B+297*A*A+864*A*B**3-378*A*B-360*B**4+81*B*B+469)/108,
 -(216*A**5-648*A**4*B+432*A**3*B*B+297*A**3+432*A*A*B**3-873*A*A*B-648*A*B**4+855*A*B*B-311*A+216*B**5-279*B**3-527*B)/108]


m,t,h,D,E,K=s.symbols('m t h D E K')
J=h*h+t*t-1
def red(p):
 p=s.cancel(p)
 n,d=s.fraction(p)
 return s.factor(s.cancel(s.rem(n,J,h)/s.rem(d,J,h)))
aa=-t/h;bb=(m+t)/h
S=aa+bb;T=aa-bb
a=(t*m+1)/(m*h);b=-1/(m*h)
Dl=m*(t*D+(1-t*t)*E);El=m*h*(-D+t*E)
def Z(f):return red(f[0].subs({A:a,B:b},simultaneous=True)*Dl+f[1].subs({A:a,B:b},simultaneous=True)*El)
s2=red(S*(8*D*T+3*h*E*T*T+28*h*E)/18+Z(f2))
s3=red(-S*(144*D*T**3+216*D*T+54*h*E*T**4+9*h*E*T*T-1676*h*E)/432+Z(f3))
M=s.Matrix([s2,s3]).jacobian([D,E])

zD=-(81*A**6-270*A**5*B+135*A**4*B**2+243*A**4+540*A**3*B**3-972*A**3*B-945*A**2*B**4-774*A**2*B**2+3075*A**2+594*A*B**5+1476*A*B**3+1122*A*B-135*B**6+27*B**4-669*B**2-1055)/486-(768*A*A+384*B*B+1280)/3888
zE=-(27*A**7-135*A**6*B+243*A**5*B**2+81*A**5-135*A**4*B**3-387*A**4*B-135*A**3*B**4+522*A**3*B**2-255*A**3+243*A**2*B**5-198*A**2*B**3-897*A**2*B-135*A*B**6-27*A*B**4+327*A*B**2+971*A+27*B**7+9*B**5+9*B**3+27*B)/162
ooD=-(A-B)*(A+B)*(3*(A-B)**4+12*(A-B)**2-112*A*B+528)/108-8*(A-B)*(A+B)/81
ooE=-(A+B)*(27*(A-B)**6+180*(A-B)**4-288*A*B*(A-B)**2-3024*(A-B)**2-6528*A*B+13120)/2592
# Compare expanded raw coefficient; the chosen decompositions can be audited independently.
c2=red(m*m*Z([zD,zE])+(ooD*D+ooE*h*E).subs({A:aa,B:bb},simultaneous=True))
def minor(u,v):return s.Poly(s.fraction(red(s.Matrix([u,v]).jacobian([D,E]).det()))[0],t).primitive()[1].as_expr()
x=minor(s2,s3);y=minor(s2,c2)
print('degrees:',s.degree(x,t),s.degree(y,t),flush=True)
R=s.factor(s.resultant(x,y,t))

assert s.degree(x,t)==5 and s.degree(y,t)==7
assert s.Poly(x,t).nth(0)!=0
p0=s.factor(s.Poly(x,t).nth(0))
print('x constant',p0,flush=True)
fl=s.factor_list(R,m)[1]
pairs=sorted((s.degree(f,m),e) for f,e in fl)
assert pairs==[(1,5),(1,5),(1,17),(6,1),(56,1)]
for f,exp in fl:
 deg=s.degree(f,m)
 if deg==1: assert s.rem(m*(m-2)*(m+2),f,m)==0
 else:
  p={6:3,56:17}[deg]
  assert all(f.subs(m,r)%p for r in range(p))
g=s.gcd(s.Poly(x.subs(m,2),t),s.Poly(y.subs(m,2),t)).monic()
assert g.as_expr()==(t**2+2*t+1)
print('mixed O/Z: exact resultant congruences and exceptional gcd verified')
