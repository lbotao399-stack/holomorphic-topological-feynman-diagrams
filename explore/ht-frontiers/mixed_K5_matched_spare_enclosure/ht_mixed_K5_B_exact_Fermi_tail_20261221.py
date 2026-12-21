from fractions import Fraction as F
from math import isqrt

delta=F(1,4096)
g=10**20
r=delta/(2-delta)
rad=F(isqrt(r.numerator*g*g//r.denominator)+1,g)
assert rad**2 > r
piU=F(3141592653589794,10**15)
log2U=F(694,1000)
# atanh expansion for log 2, ratio 1/3.
z=F(1,3)
assert 2*sum((z**(2*n+1)/(2*n+1) for n in range(8)),F())+2*z**17/(17*(1-z*z)) < log2U
Q=12*log2U
tx=delta*rad*(1+piU/2)/8
tq=delta**2*(2*Q+3)/64
U=F("0.013580021328330201")+tx+tq
for label,a in [("x tail",tx),("q tail",tq),("total tail",tx+tq),("B upper",U)]:
    p=10**18
    print(label, -(-a.numerator*p//a.denominator), f"/ {p}")
assert U<F("0.013580922")
