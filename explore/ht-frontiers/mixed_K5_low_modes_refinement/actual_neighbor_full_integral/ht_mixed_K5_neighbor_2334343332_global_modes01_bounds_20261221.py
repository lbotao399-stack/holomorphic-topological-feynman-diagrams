"""Exact physical bounds for actual adjacent Schwinger label 2334343332."""
from fractions import Fraction as F
from math import isqrt,factorial
from pathlib import Path
from hashlib import sha256
import json
P=Path(__file__).resolve().parent
b=(P/'ht_mixed_K5_neighbor_2334343332_directed_modes01_20261221.json').read_bytes()
assert sha256(b).hexdigest()=='80e38a9418c44286c17581d4e6e9ea655a35e64c10a944d6ba6fe08f15b49379'
r=json.loads(b.splitlines()[0])
assert (r['B0'],r['J0'],r['NM'],r['siteCells'])==(24,10,2,[57600]*3)
lo=F('3.141592653589793');hi=F('3.141592653589794')
def sqrt(x,up):
    D=10**45
    y=isqrt(x.numerator*D*D//x.denominator)
    return F(y+bool(up),D)
# Site squared L² norm constants via exact star Gamma factors
# (rational multiplier, sqrt(pi) power).
def gam(z):
    z=F(z)
    if z.denominator==1:return F(factorial(z.numerator-1)),0
    assert z.denominator==2
    p=F(1)
    while z>F(1,2):z-=1;p*=z
    return p,1
def norm2(a,b,c):
    S=a+b+c;p=F(4,2**(a+b+1));ev=-3
    for z in [F(S-1,2),F(S,2)-a,F(S,2)-b,F(S,2)-c]:
        r,q=gam(z);p*=r;ev+=q
    for z in [a,b,c]:
        r,q=gam(z);p/=r;ev-=q
    return p,ev
assert norm2(2,2,2)==(F(3,32),-2)
assert norm2(3,2,2)==norm2(2,3,2)==(F(1,64),0)

def DS(a,b,c):return (4*a*a-1)*(4*b*b-1)*(4*c*c-1)
m0=hi**2*sqrt(3*hi/DS(F(27,32),F(27,32),F(21,32)),True)/4
m1=hi**2*sqrt(3*hi/DS(2,2,F(3,2)),True)/16
tail=hi*sqrt(3*hi/DS(3,3,F(5,2)),True)/5
S=256*lo*sqrt(lo,False)
l0,l1=[S*F(a) for a in r['modes']] # exact archive binary64 dyadic values
def out(x,up):
    D=10**13;n=x.numerator*D;k=-((-n)//x.denominator) if up else n//x.denominator
    return f'{k//D}.{k%D:013d}'
for i,L,U in [(0,l0,m0),(1,l1,m1)]:
    assert 0<L<U
    print('physical neighbor J/4 mode',i,'[',out(L,False),',',out(U,True),']')
print('positive full tail k>=2 [0,',out(tail,True),']')
print('full fixed neighbor J/4 [',out(l0+l1,False),',',out(m0+m1+tail,True),']')
# Convert to the *original* positive Schwinger scalar I, upstream proof pi^(3/2)/3 J.
source_lo=4*lo*sqrt(lo,False)/3
source_hi=4*hi*sqrt(hi,True)/3
print('full fixed original Schwinger I_5/2 [',out((l0+l1)*source_lo,False),',',out((m0+m1+tail)*source_hi,True),']')
