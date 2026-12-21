from math import comb, factorial
from fractions import Fraction
from functools import lru_cache
@lru_cache(None)
def S(n):
    den=[1]+[0]*n
    for j in range(1,n+1):
        for rep in range(3):
            for k in range(1,n+1): den[k]+=j*den[k-1]
    out=0
    for t in range(n+1):
        a=[1]+[0]*n
        for h in [*range(-2*n,2*n+1),0]:
            for k in range(n,0,-1): a[k]-=(t+h)*a[k-1]
        out+=(-1)**t*comb(n,t)**3*sum(a[j]*den[n-j] for j in range(n+1))
    return Fraction(out,factorial(n))
def mod(a,p):
    assert a.denominator%p
    return a.numerator*pow(a.denominator,-1,p)%p
for p in (3,5,7):
    for a in range(p):
        for r in range(p):
            assert mod(S(a*p+r)-S(a)*S(r),p)==0,(p,a,r)
    print(p,p*p)
assert [S(i) for i in range(6)] == [1,6,126,3948,149310,6300756]
print("83 exact two-digit residues and 6 small absolute checks")
