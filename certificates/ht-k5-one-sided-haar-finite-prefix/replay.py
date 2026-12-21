from fractions import Fraction as F
from pathlib import Path
import sys,json
B=json.loads(Path(sys.argv[1]).read_text())
aL,aU,eL,eU=(list(map(F,B[k])) for k in ('aL','aU','eL','eU'))
A=F(B['A'])
X=F(1773,1000)*F(45,112)*F(22,7)
assert F(1773,1000)**2>F(22,7)
def per_mode(k):
    b=k-F(1,2)
    return F(9,32)*F(8,15)*X/120*(k+1)**5*(F(40,(2*k+1)*(2*k+3))/b**6+F(60,2*k+1)/b**7)
def cap(N,M=256):
    return sum(per_mode(k) for k in range(N,M))+X/40*(F(M+1)/(M-F(1,2)))**5/(M-1)**2
def w(k):return F((k+1)**5,120)
x=aL[:]; rem=A-sum(x); assert rem>=0
for k in range(3,-1,-1):
    d=min(rem,aU[k]-x[k]); assert d>=0
    x[k]+=d;rem-=d
L=sum(w(k)*(aL[k]-eU[k]) for k in range(4))
L+=sum(max(w(k)*(aL[k]-eU[k]),-F(5,9)*per_mode(k)) for k in range(4,7))
U=sum(w(k)*(x[k]-eL[k]) for k in range(4))
U+=sum(F(4,9)*per_mode(k) for k in range(4,7))
assert L>F('-.23293') and U<F('.037997')
L-=cap(7);U+=cap(7)
assert L>F('-.235828') and U<F('.040896')
print('whole signed regular',float(L),float(U))
