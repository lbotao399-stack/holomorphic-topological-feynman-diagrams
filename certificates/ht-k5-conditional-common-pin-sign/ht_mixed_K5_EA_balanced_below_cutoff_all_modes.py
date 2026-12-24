from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
from hashlib import sha256
root=Path(__file__).resolve().parent
assert sha256((root/'ht_mixed_K5_EA_balanced_below_cutoff_integrated_sign.md').read_bytes()).hexdigest()=='4a6ecc6451c91209ebc0344eb4cc589fd32cd1c559fb92c2447921f4445c7a3a'
# Exact positive generating numerator recurrence for (z d/dz+1)^5.
P=[1]
for d in range(1,6):
    Q=[0]*(len(P)+1)
    for k,c in enumerate(P):
        Q[k]+=(k+1)*c; Q[k+1]+=(d-k-1)*c
    while Q and Q[-1]==0:Q.pop()
    P=Q
assert P==[1,26,66,26,1]
r=F(149708,100000)
T=r-1/r+(r*r-r)/(r**3+1)
assert r**4>5 and F(0)<1/T-1<F(4,168750)
def f(k):return F((k+1)**5,5**k)*F(comb(2*k,k)//(k+1),4**k)
rate=F(1,5)*F(8,7)**5
assert sum(f(k) for k in range(6))+f(6)/(1-rate)<5
assert F(4)*F(9,4)*F(8,5)<15
def ch(x):return (x+1/x)/2
assert F(115,54)<ch(F(41,10))
assert F(5,11)**3*F(10,41)**3>F(1,750)
lam=ch(F(49,25))-1
assert lam*lam+F(3,2)*lam>F(11,10)**4/4
assert F(11,10)-F(5,6)==F(4,15)
assert F(4,15)*F(1,750)*F(1,15)==F(4,168750)
print('all-mode balanced below-cutoff sign: exact shared-owner constants passed')
