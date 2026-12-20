from fractions import Fraction as Q
from math import isqrt,factorial,comb
def cs(n):
    i=isqrt(n)
    return i+(i*i!=n)
E,n,h,q=15,8,7,24
B=3+8*n*(E-1)
H=8*E*h*comb(E,h)
K=(2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h
   *3**n*(8*cs(E*n))*(2*cs(E))**n)
def term(d):
    m=h-d
    return (comb(E-1,d)*comb(E-1,m)*2**d*(2*cs(n*E))**m*cs(2*m)**m
            *(2*cs(B))**(d-1)*(2*cs(B)+2*B)*q**(E-1-d))
C=K*max(term(d) for d in range(1,h+1))
assert C<10**124 and Q(138*(q-1),q)>132
F=lambda v:(v-1)**3/Q(2)+2
assert F(0)==Q(3,2) and F(-1)==-2
assert Q(1,42)*Q(1,9)*Q(3,2)==Q(1,252)
assert Q(1,42)*Q(1,9)*2==Q(1,189)
assert Q(14,15*10**8)<Q(1,252)
assert Q(252,10**8)<Q(3,10**6)
print("Rank-seven corrected normalization margins, exact source switch and derivative certificate checked.")
