from fractions import Fraction as Q
from math import comb,factorial,isqrt
def cs(x):
 y=isqrt(x)
 return y+(y*y!=x)
E,n,h,B,H=9,5,4,323,36288
base=2**E*factorial(E)*2**h*comb(E-1,h)*factorial(h)*H**h*3**n*(2*cs(E))**n*(n+1+2*(1+8*cs(n*E)))
def term(d):
 m=h-d
 return (comb(E-1,d)*comb(E-1,m)*2**d*(2*cs(n*E))**m*2**(m+1)*(1+cs(2*(m+1))**(m+1))
         *(2*cs(B))**(d-1)*(6*cs(B)+2*B+2)*2**(E-1-d))
C=base*max(term(d) for d in range(1,h+1))
assert C*16**8<10**64 and C*32**16<10**78
assert Q(59*7+64,8)-76*Q(133,160)<-Q(7,2)
assert Q(59*7+78,8)-80*Q(133,160)<-5
assert Q(996,1000)-Q(7,2)*Q(1,8)>Q(55,100)
assert 2+Q(10,3)<6
print("Exact weighted log moments, fractional low-width slopes and no-zero interval arithmetic checked.")
