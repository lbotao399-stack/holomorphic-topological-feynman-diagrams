"""Tiny exact polynomial audit of the positive Catalan numerator and signs."""
from math import factorial
import sympy as s
n,z,q,j=s.symbols("n z q j")
def cr(r,a):
    return s.S.One if not r else a*s.prod(a+r+i for i in range(1,r))/(4**r*factorial(r))
def hm(m):
    return sum(s.rf(s.Rational(5,2),m-2*q)/factorial(m-2*q) for q in range(m//2+1))
def bm(m):
    return s.S.Zero if m<0 else sum(cr(r,n+s.S.Half)*hm(m-2*r) for r in range(m//2+1))
for j0 in range(7):
    old=s.expand((n+4*j0+5)*bm(2*j0)-(2*j0+1)*bm(2*j0+1)-(n+2*j0+4)*bm(2*j0-1))
    new=s.expand(sum(cr(r,n+1)*((n+s.Rational(3,2))*s.rf(s.Rational(5,2),j0-r)+s.rf(2,j0-r))/factorial(j0-r) for r in range(j0+1)))
    assert s.expand(old-new)==0
    print("same exact polynomial in n, j =",j0)
P=-8*j**3+148*j**2+513*j+720
assert P.subs(j,21)==2673
assert s.expand(P.subs(j,j+22))==-1546-4591*j-380*j*j-8*j**3
print("degree-d rightmost minor obstruction verified")
