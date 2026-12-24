from fractions import Fraction
import sympy as s
a,C,c,alpha = s.symbols("a C c alpha",positive=True)
beta=1-alpha
P=a+C+c
M=s.Matrix([[a+c/(4*alpha*beta),c*(alpha-beta)/(4*alpha*beta)],
            [c*(alpha-beta)/(4*alpha*beta),C+c/(4*alpha*beta)]])
assert s.simplify(M.det()-a*C-c*P/(4*alpha*beta))==0
rho,z=s.symbols("rho z",positive=True)
t=1-rho-z
D=s.Matrix([C*rho/t,C*z/t]).jacobian((rho,z)).det()
assert s.simplify(D-C**2/t**3)==0
x=s.symbols("x",positive=True)
J=s.pi/2*s.integrate(x**s.Rational(5,2)*(1-s.sqrt(x)),(x,0,1))
assert J==s.pi/56
assert 6/s.pi*J==s.Rational(3,28)
assert Fraction(1,9)*Fraction(3,28)==Fraction(1,84)
assert Fraction(1,2)*Fraction(1,84)*Fraction(1,9)==Fraction(1,1512)
print("Endpoint determinant, projective Jacobian, exact odd period ratio and rank-seven magnitude verified.")

from math import factorial,comb,isqrt
def c2(m):
    n=isqrt(m)
    return n+(n*n!=m)
E,n,h=15,8,7
B=3+8*n*(E-1)
H=8*E*h*comb(E,h)
Cb=(2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h
    *(2*c2(n)*(n+E))**E*2**E*(1+c2(2*E)**E)
    *3**n*c2(24*c2(E*n))*2**(E-1)
    *(2*c2(B))**(E-1)*c2(c2(4*B))**3)
assert (B,H)==(899,5405400)
assert Cb<10**159 and Cb*1512<10**165
print("Exact finite width comparison verified.")
