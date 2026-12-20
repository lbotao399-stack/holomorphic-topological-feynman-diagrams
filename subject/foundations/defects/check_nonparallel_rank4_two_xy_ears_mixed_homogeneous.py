from fractions import Fraction as F
import sympy as S
import mpmath as mp
x,R=S.symbols("x R",positive=True)
jac=S.det(S.Matrix([R*x,R*R*(1-x*x)]).jacobian([R,x]))
assert S.simplify(jac+2*R*R)==0
I=S.integrate(x*x*(1-x*x),(x,0,1))
B=S.gamma(S.Rational(3,2))**2/S.gamma(3)
assert I==S.Rational(2,15) and S.simplify(S.pi**2*I*B-S.pi**3/60)==0
ordinary=F(32,15)*(2*(4+4+2)+4)
one=F(2,3)*4*25
two=F(2,3)*4*10
double=F(16,3)*9
assert ordinary<52 and one<67 and two<27 and double<=48
assert ordinary+one+two+double<210
assert F(27,60)*1000-210==240

mp.mp.dps=40
for a,b,c,d in ([.31,.58,.19,.44],[.49,.02,.13,.75],[.21,.35,.67,.11]):
 a,b,c,d=map(mp.mpf,(a,b,c,d))
 l=a-1j*b; m=c-1j*d
 Phi=lambda l,m:(l+m)*mp.log(l+m)-l*mp.log(l)-m*mp.log(m)
 D=lambda a,b,r:mp.expm1(-a*r)-2*mp.exp(-a*r)*mp.sin(b*r/2)**2
 Ea=lambda r:mp.exp(-a*r)*mp.sin(b*r)
 Ec=lambda r:mp.exp(-c*r)*mp.sin(d*r)
 expected=((mp.re(Phi(l,m)+Phi(l,m.conjugate()))/2),
           (mp.atan((b+d)/(a+c))+mp.atan((b-d)/(a+c)))/2-mp.atan(b/a),
           ((a+c)/((a+c)**2+(b-d)**2)-(a+c)/((a+c)**2+(b+d)**2))/2)
 funcs=(lambda r:D(a,b,r)*D(c,d,r)/r**2,lambda r:Ea(r)*D(c,d,r)/r,lambda r:Ea(r)*Ec(r))
 for fn,x0 in zip(funcs,expected):
  val=mp.quad(fn,[mp.mpf('1e-30'),1,5,20,50,100,200,mp.inf])
  assert abs(val-x0)<mp.mpf('1e-24'),(val,x0)
print("Exact polar/scaling and nonzero named mixed-direction budget passed.")
print("All three elementary radial kernels independently replayed in three unequal parameter cases.")
