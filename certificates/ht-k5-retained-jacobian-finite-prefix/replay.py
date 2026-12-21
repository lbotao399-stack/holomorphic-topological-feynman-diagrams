from fractions import Fraction as F
from pathlib import Path
import json,sys
D=json.loads(Path(sys.argv[1]).read_text())
aL,aU,eL,eU=(list(map(F,D[k])) for k in ('aL','aU','eL','eU'))
A=F(D['A'])
X=F(1773,1000)*F(45,112)*F(22,7)
assert F(1773,1000)**2>F(22,7)
def per_mode(k):
    b=k-F(1,2)
    return F(9,32)*F(8,15)*X/120*(k+1)**5*(F(40,(2*k+1)*(2*k+3))/b**6+F(60,2*k+1)/b**7)
def cap(N,M=256):
    return sum(per_mode(k) for k in range(N,M))+X/40*(F(M+1)/(M-F(1,2)))**5/(M-1)**2
p={0:1,2:5,4:-5,6:-1}
avg=sum(F(v,4)*sum(F(w,i+j+1) for i,w in p.items()) for j,v in [(0,1),(2,2),(4,1)])/sum(F(w,i+1) for i,w in p.items())
assert avg==F(76,165)
def b(k,side):
    m=F(k)-F(1,2)
    q=F(4,9)*avg if side>0 else F(5,9)
    return q*F(9,32)*F(8,15)*X/120*(k+1)**5*(F(40,(2*k+1)*(2*k+3))/m**6*(2*m+1)/(2*m+7)+F(60,2*k+1)/m**7*(2*m+1)/(2*m+8))
x=aL[:]; rem=A-sum(x)
for k in [2,1,0]:
    d=min(rem,aU[k]-x[k]);assert d>=0;x[k]+=d;rem-=d
w=lambda k:F((k+1)**5,120)
L=w(0)*(aL[0]-eU[0])+sum(max(w(k)*(aL[k]-eU[k]),-b(k,-1)) for k in range(1,7))-cap(7)
U=sum(w(k)*(x[k]-eL[k]) for k in range(3))+sum(b(k,1) for k in range(3,7))+cap(7)
assert L>F('-.227850') and U<F('.027836')
print('finite upper contributions k0..6',*[float(w(k)*(x[k]-eL[k]) if k<3 else b(k,1)) for k in range(7)])
print('actual whole signed regular interval',float(L),float(U))
