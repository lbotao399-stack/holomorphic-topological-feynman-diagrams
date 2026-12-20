from fractions import Fraction
from itertools import product
from math import isqrt, comb, factorial

# Jacobian signs of the k-1 relative radial variables.
for k in range(1,10):
    orient={sgn:(-sgn)**(k-1) for sgn in (-1,1)}
    relative=orient[-1]+orient[1]
    assert relative==1+(-1)**(k-1)
    assert Fraction(relative,2**k)==(0 if k%2==0 else Fraction(1,2**(k-1)))
    # Parity product at shared s: each block product is +1; highest edge alone fixes it.
    assert (-1)**(1+3*k)==(1 if k%2 else -1)

assert 2**2*Fraction(1,4)*Fraction(1,9)**3==Fraction(1,729)
assert 2**2*Fraction(1,4)*Fraction(1,6)**3==Fraction(1,216)
def c2(n):
    k=isqrt(n)
    return k+int(k*k!=n)
E,n,h=19,10,9
B=3+8*n*(E-1)
H=8*E*h*comb(E,h)
C=(2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h
   *(2*c2(n)*(n+E))**E*2**E*(1+c2(2*E)**E)
   *3**n*c2(24*c2(E*n))*2**(E-1)
   *(2*c2(B))**(E-1)*c2(c2(4*B))**3)
assert C<10**224 and 864*C<10**230
print("Sector parity, three-block amplitudes, and explicit width bound passed.")
