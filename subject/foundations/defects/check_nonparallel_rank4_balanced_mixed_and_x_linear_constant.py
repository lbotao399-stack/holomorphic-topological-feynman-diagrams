import sympy as S
from fractions import Fraction as F
from scipy.integrate import quad
import math

x=S.symbols("x",positive=True)
I=[S.pi/(2*x)]
for n in range(1,4):
    I.append(S.factor((S.pi*S.binomial(2*n-2,n-1)/(2*4**(n-1))-I[-1])/(x*x-1)))
J=S.factor(7*S.pi/12-x*(I[3]/3+I[2]/2+I[1]/3))
assert S.factor(J-S.pi*x*(28*x*x+67*x+41)/(48*(1+x)**3))==0
integral=S.integrate(x*(1-x*x)**2*J,(x,0,1))
assert S.simplify(integral-S.pi*(15*S.log(2)-7)/90)==0
lo=2*(F(1,3)+F(1,81));hi=lo+F(2,5)*F(1,3)**5*F(9,8)
assert lo>F(69,100) and hi<F(7,10)
z=S.symbols("z",real=True)
assert S.simplify(S.integrate(z**4*(1-z)**4/(1+z*z),(z,0,1))-(S.Rational(22,7)-S.pi))==0
assert 16*F(69,100)-F(22,7)*(15*F(7,10)-7)==F(1,25)

r,s=S.symbols("r s",positive=True)
# Logarithmic finite parts in the inner spatial integral.
beta=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
log_inner=beta(2,S.Rational(3,2))*(S.digamma(S.Rational(3,2))-S.digamma(S.Rational(7,2)))+beta(S.Rational(3,2),2)*(S.digamma(2)-S.digamma(S.Rational(7,2)))
assert S.simplify(log_inner+S.Rational(2,5)-S.Rational(8,15)*S.log(2)+S.Rational(98,225))==0
CL=S.pi**3*(S.log(2)/60-S.Rational(49,3600))

M=[S.pi/(2*(1+r)**2)]
for j in (0,1):
    M.append(S.factor((M[-1]-beta(S.Rational(3,2)+j,S.Rational(3,2)))/(1-r*r)))
N=S.expand((s*s+s+S.Rational(1,3))*(r*r/8-r**4/8+r**6/24)+s*(s+S.Rational(1,2))*(r**4/12-r**6/30))
ans=S.integrate(S.factor(sum(N.coeff(s,j)*M[j] for j in range(3))),(r,0,1))
assert S.simplify(S.expand_log(ans,force=True)-S.pi*(1037-960*S.log(2))/57600)==0
E1=S.pi*((S.EulerGamma-1-S.log(2))/60+S.Rational(13,900))
bound=-S.pi/768
out=S.pi**2*(E1+bound-ans)
assert S.simplify(S.expand_log(out,force=True)-S.pi**3*(24*S.EulerGamma-31)/1440)==0
expected=S.pi**3*(403-120*S.EulerGamma-120*S.log(2))/900
assert S.simplify(S.expand_log(-8*(out+CL)+S.pi**3/6,force=True)-expected)==0
print("Balanced positive lower bound and both closed finite parts verified exactly.")

# Independent low-dimensional quadrature of the outer residual after radial matching.
gamma=0.5772156649015328606
def inn(s):
    def f(r):
        th=math.atan(r*math.sqrt(s/(1-s)))
        D=1-s+s*r*r
        p=r*r*(1-r*r)*(s+.5)*math.sqrt(s*(1-s))*(gamma-1+.5*math.log(s)+.5*math.log(D)-math.log(r))
        q=(r*(1-r*r)**2*(s*s+s+1/3)/4-r**3*(1-r*r)*s*(s+.5))*th
        return p+q
    return quad(f,0,1,epsabs=1e-12)[0]
num=math.pi**2*quad(inn,0,1,epsabs=1e-11)[0]
assert abs(num-float(out.evalf()))<3e-9
print("Independent already-convergent outer quadrature:",num)
print("Completed full x-ear coefficient:",float(expected.evalf()))
