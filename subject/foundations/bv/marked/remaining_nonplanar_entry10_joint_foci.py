from fractions import Fraction as F
a=b=F(1,4096); U=F(44200); V=F(1020); W=F(4000,3)
bounds=(U*V/32*(a**4*b/4+a**3*b**2/6),
        U*W/32*(1+a+b)*a**3*b**2/6,
        U*V/32*(1+a)*(1+a+b)*a**2*b/2,
        U*W/32*(1+a)*(2+a+b)*a**2*b**2/4)
print([float(x) for x in bounds],float(sum(bounds)))
assert sum(bounds)<F(103,10**7)
