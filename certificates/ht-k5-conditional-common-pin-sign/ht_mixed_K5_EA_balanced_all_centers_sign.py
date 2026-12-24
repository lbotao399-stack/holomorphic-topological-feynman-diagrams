from fractions import Fraction as F
from math import factorial,comb
from pathlib import Path
from hashlib import sha256
p=Path(__file__).resolve().parent/'ht_mixed_K5_EA_balanced_cube_jensen_sign_radius.md'
assert sha256(p.read_bytes()).hexdigest()=='9ae06169d5bdb5f76ce29bf224aca9c8d65916b1f9afa29943cbef73e91e2366'
def lowexp(x,N):return sum(x**k/factorial(k) for k in range(N+1))
assert lowexp(F(5),8)>121
assert lowexp(F(7,10),3)>2
assert F(61,60)*5<6
assert F(12,5)*F(7,10)+F(1,4)<2
r=F(1497,1000)
assert r**4>5 and r>F(36,25) and r>F(149,100)
K=lambda x:(1+x**-2)/(x+1/x-2)
assert K(F(149,100))**2*K(F(149,100)**2)<256
z=F(5,54)
H=sum((k+1)**5*z**(k+1)*F(comb(2*k,k)//(k+1),4**k) for k in range(5))
assert H>F('.192')
assert 5*2*6**2==360
T=r-1/r+(r*r-r)/(r**3+1)
assert 0<F(5,6)*(1/T-1)<F('.000129')<F(4,15)*F('.192')/360
print('exact all-center pin regularization and sign margins passed')
