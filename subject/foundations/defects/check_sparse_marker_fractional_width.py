from fractions import Fraction as Q
from math import comb,factorial,isqrt
def cs(n):
    i=isqrt(n)
    return i+(i*i!=n)
E,n,h,q=23,12,11,28
B=3+8*n*(E-1)
H=8*E*h*comb(E,h)
K=(2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h
   *3**n*(8*cs(E*n))*(2*cs(E))**n)
def term(d):
    m=h-d
    return (comb(E-1,d)*comb(E-1,m)*2**d*(2*cs(n*E))**m
            *cs(2*m)**m*(2*cs(B))**(d-1)*(2*cs(B)+2*B)*q**(E-1-d))
d=max(range(1,h+1),key=term)
C=K*term(d)
assert (d,B,H)==(1,2115,2736605872)
assert C<10**234
assert Q(255*(q-1),q)>245
assert Q(24,23)**11<2
assert Q(2,10**11)<Q(5,10**8)/1024
print("Column/slot constants, maximizing affine count, fractional width and broad margin checked.")
