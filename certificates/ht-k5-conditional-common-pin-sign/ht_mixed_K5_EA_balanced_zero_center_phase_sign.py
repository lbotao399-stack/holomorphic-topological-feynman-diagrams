from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
from hashlib import sha256
p=Path(__file__).resolve().parent/'ht_mixed_K5_EA_balanced_all_centers_sign.md'
assert sha256(p.read_bytes()).hexdigest()=='20b1d4427e3ea6d160ba368295bb38dcc7b2c26f627ad945f9651f1788e9d15d'
r=F(149635,100000)
assert r**4>5
def exp_lo(x,n):return sum(x**k/factorial(k) for k in range(n+1))
assert exp_lo(F(13,32),4)>F(3,2)
assert exp_lo(F(33,10),9)>F(249,49)**2
assert F(33,10)*(F(149,100)+F(100,149))/2<F(18,5)
assert 2*(F(1,2)+F(1,2)**3/3+F(1,2)**5/5)>F(109,100)
a=lambda k:F((k+1)**5,5**k)*F(comb(2*k,k)//(k+1),4**k)
t=F(1,5)*F(8,7)**5
H0=sum(a(k) for k in range(6))+a(6)/(1-t)
H1=sum(a(k)/(k+1) for k in range(6))+a(6)/7/(1-t)
assert F(2,5)*(F(13,8)*H0+H1)<F(104,25)
assert F(104,25)*F(18,5)**2/F(109,100)<50
T=r-1/r+(r*r-r)/(r**3+1)
assert 0<F(5,6)*(1/T-1)<F('.001019')<F(4,15)*F('.192')/50
print('exact zero-center mode-summed phase margins passed')
