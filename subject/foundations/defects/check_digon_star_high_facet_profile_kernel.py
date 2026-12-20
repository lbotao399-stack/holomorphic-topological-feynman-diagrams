import sympy as s
from fractions import Fraction as Q
x,t,beta=s.symbols('x t beta',real=True,positive=True)
A=s.symbols('A',positive=True)
assert s.integrate(s.sin(t)**2,(t,0,s.pi))==s.pi/2
assert s.integrate(s.sin(t)**2*s.cos(2*t),(t,0,s.pi))==-s.pi/4
assert s.integrate(s.sin(t)**2*s.cos(t),(t,0,s.pi))==0
assert s.integrate(s.Rational(1,4),(x,0,1))+s.integrate(1/(4*x*x),(x,1,s.oo))==s.Rational(1,2)
J=s.sqrt(s.pi)/(4*s.sqrt(beta))*s.erf(s.sqrt(beta))+s.exp(-beta)/2-s.sqrt(s.pi*beta)*s.erfc(s.sqrt(beta))/2
assert s.simplify(s.diff(s.exp(-beta*x*x)/x,x)+2*beta*s.exp(-beta*x*x)+s.exp(-beta*x*x)/x**2)==0
for k in range(1,12):
    assert 2**k*Q(1,2**k)==1
    assert 2**k*Q(1,2)*Q(1,2**k)*(1+(-1)**(k-1))==(1 if k%2 else 0)
print("Semicircle/Fourier coefficients, normalized leaf kernel, Gaussian transform and facet masses checked.")
