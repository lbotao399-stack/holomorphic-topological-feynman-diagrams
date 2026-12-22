from fractions import Fraction as F
from math import comb
from pathlib import Path
from hashlib import sha256
p=Path(__file__).resolve().parent/'ht_mixed_K5_EA_balanced_below_cutoff_all_modes.md'
assert sha256(p.read_bytes()).hexdigest()=='4599c5e8044740c167e6804137a5be0782b90a2f66b453c82e4e95021a8eec62'
r=F(149575,100000); R=F(3,2)
def ch(v):return (v+1/v)/2
assert r**4>5
Cs=(F(53,50),F(63,50),F(17,10))
for C,v in zip(Cs,[F(201,100)/r,F(201,100),F(201,100)*R]):
    assert ch(v)<C
assert F(37,32)**2>F(4,3)
assert F(1,4)*(F(1,3)+F(1,4)/(5*(1-F(1,4))))==F(1,10)
assert ch(R)*F(17,16)**2 < ch(F(2))
assert ch(R**2)*F(17,16)**2 < ch(F(27,10))
assert 1/(4*F(27,10))==F(5,54)
z=F(5,54)
cat=lambda k:F(comb(2*k,k)//(k+1),4**k)
H=sum((k+1)**5*z**(k+1)*cat(k) for k in range(5))
cube=F(1)
for C in Cs:cube*=1/C+1/(12*C**3)
assert H*cube>F('.09853')
T=lambda x:x-1/x+(x*x-x)/(x**3+1)
assert 0<F(5,6)*(1/T(r)-1)<F('.001843')
top=F(72,5)*F(49,50)
a=lambda k:(k+1)**5*F(1,5)**k*cat(k)
assert sum(a(i) for i in range(6))+a(6)/(1-F(1,5)*F(8,7)**5)<F(49,10)
assert F(4,15)*F('.09853')/top>F('.00186')
print('exact cube pin/Jensen widening margins passed')
