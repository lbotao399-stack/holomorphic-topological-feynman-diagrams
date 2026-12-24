import sympy as S
import mpmath as mp

z,m,s,A=S.symbols("z m s A",positive=True)
a=4*A*A+(z-m)**2/(s*(1-s))
cauchy=2*A/(S.pi*S.sqrt(s*(1-s)))/a
width=2*A*S.sqrt(s*(1-s))
assert S.simplify(cauchy-width/(S.pi*((z-m)**2+width**2)))==0
mp.mp.dps=35
for v in (mp.mpf("0"),mp.mpf(".3"),mp.mpf(".8"),mp.mpf("1.7"),mp.mpf("4")):
    mixture=mp.quad(lambda t:mp.sqrt(1-t*t)/(1+v*v-2*v*t),[-1,0,1])/(2*mp.pi)
    W=mp.mpf(".25") if abs(v)<=1 else 1/(4*v*v)
    assert abs(mixture-W)<mp.mpf("1e-28")

# Asymptotic formal sin/cos coefficients from the tail sine integral.
x=S.symbols("x",positive=True)
cs,ss=S.symbols("cs ss")
a_series=-cs/x-ss/x**2+2*cs/x**3+6*ss/x**4-24*cs/x**5-120*ss/x**6+720*cs/x**7
U=S.expand((cs+ss/x+x*a_series)/2)
assert S.expand(U-(cs/x**2+3*ss/x**3-12*cs/x**4-60*ss/x**5+360*cs/x**6))==0
V=S.pi**2/16*((S.Rational(4,3)-S.pi*x/4)*U+S.pi/4*(x*cs-ss)/x**2)
for k,want in ([2,S.pi**2/16*(S.Rational(4,3)*cs-S.pi*ss)],
               [3,S.pi**2/16*(4*ss+3*S.pi*cs)],
               [4,S.pi**2/16*(-16*cs+15*S.pi*ss)]):
    assert S.simplify(S.expand(V).coeff(x,-k)-want)==0
# Diagnostic finite parts and ordinary analytic coefficients.
T=S.symbols("T",positive=True)
assert S.integrate(z*z/2,(z,0,1))+S.integrate(S.Rational(1,2),(z,1,T))==T/2-S.Rational(1,3)
U_small=1-S.pi*x/4+x*x/6
tail=-x/3+x**3/30
V_small=S.pi**2/16*((S.Rational(4,3)-S.pi*x/4)*U_small+S.pi*tail/4)
fpV=S.simplify(-2*S.expand(V_small).coeff(x,2))
assert fpV==-S.pi**2/36-S.pi**4/128
assert S.simplify(4*S.pi**2/9-S.Rational(1,3)*4*S.pi**2/3)==0
assert S.simplify(10*S.pi**2/9+8*fpV-(8*S.pi**2/9-S.pi**4/16))==0
print("Direct Cauchy/semicircle profile measure, high-frequency coefficients and finite-part moments passed.")
