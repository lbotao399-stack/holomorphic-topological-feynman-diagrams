from fractions import Fraction as F
from math import factorial
from pathlib import Path
from hashlib import sha256
root=Path(__file__).resolve().parent
pins={
'ht_mixed_K5_EA_balanced_zero_center_phase_sign.md':'a03be86d7a87e7d06d24af1ece297b5f696fdc2c75b9086e71100730e0e91e12',
'ht_mixed_K5_EA_open_unequal_gap_continuation.md':'0edcdb31fab580e554570cc522566c5911ad4b3b89e740ed20f1a1c852c048ea',
}
for name,h in pins.items():assert sha256((root/name).read_bytes()).hexdigest()==h
def exp_lo(x,N=8):return sum(x**k/factorial(k) for k in range(N+1))
def exp_hi(x,N=8):return exp_lo(x,N)+x**(N+1)/factorial(N+1)/(1-x/(N+2))
r=F(2993,2000)
assert exp_hi(F(79,200))<r<exp_lo(F(9,20))
assert r**5-r**4-r-1<0 and r>F(149635,100000)
assert exp_lo(F(3,2))>4 and exp_hi(F(3,2))<5
assert exp_hi(F(1))<3 and exp_hi(F(1,2))<2
T=r-1/r+(r*r-r)/(r**3+1)
P=(r**3+r**-3-r*r-r**-2)/2
assert P>F(2,5) and F(5,6)*(1/T-1)<F('.000813')
assert F('.001024')-F('.000813')>F('.0002')
assert F(12,13)**2>F(4,5)
assert F(2,5)*F('.192')*F(3,4)*F(4,5)*F('.0002')>F(1,120000)
assert 1/(F(3,8)**4*F(3,4)**2)<90
assert 1+2/F(3,8)<7 and (1+1/F(3,8))*(1+2/F(3,8))/2<12
assert (F(128,9))**2<203
z=F(1,4); p=[1,26,66,26,1]
Pz=sum(c*z**k for k,c in enumerate(p))
dP=sum(k*c*z**(k-1) for k,c in enumerate(p) if k)
assert Pz/(1-z)**6<70
assert dP/(1-z)**6+6*Pz/(1-z)**7<1000
B=90*3*8*3*70
D=42*B+90*3*(30*3*70+8*72*70+8*3*1000*F(21,2))
assert D==99678600
assert 64*D+B*16*(4*203+8)<2**34
assert F(2**34,2**52)<F(1,120000)
print('exact unequal-gap radius and phase/pin Lipschitz margins passed')
