from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
p=Path(__file__).resolve().parent
z=run_path(str(p/'ht_mixed_K5_EA_Haar_holder_whole_prefix_tail.py'))
old=z['old']; aL=old['aL']; aU=old['aU']; eL=old['eL']; eU=old['s']['eU']; A=old['A']
def w(k):return F((k+1)**5,120)
x=aL[:]; rem=A-sum(x); assert rem>=0
for k in range(3,-1,-1):
    d=min(rem,aU[k]-x[k]); assert d>=0
    x[k]+=d;rem-=d
L=sum(w(k)*(aL[k]-eU[k]) for k in range(4))
L+=sum(max(w(k)*(aL[k]-eU[k]),-F(5,9)*z['per_mode'](k)) for k in range(4,7))
U=sum(w(k)*(x[k]-eL[k]) for k in range(4))
U+=sum(F(4,9)*z['per_mode'](k) for k in range(4,7))
assert L>F('-.23293') and U<F('.037997')
L-=z['cap'](7);U+=z['cap'](7)
assert L>F('-.235828') and U<F('.040896')
print('whole signed regular',float(L),float(U))
