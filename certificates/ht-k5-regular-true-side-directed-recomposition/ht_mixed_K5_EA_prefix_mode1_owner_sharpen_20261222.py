from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
p=Path(__file__).resolve().parent
s=run_path(str(p/'ht_mixed_K5_EA_prefix7_readback_20261222.py'))
aL=s['aL']; aU=s['aU'][:]; eL=s['eL']; W=s['W']; A=s['A']
rim=sum(map(F,['.036867173661350','.00302209298225','.000385870014534']))
aU[1]=F('.02376582105324895')+rim/5
assert aU[1]<F('.031821')
opt=aL[:]; budget=A-sum(opt)
for k in range(6,-1,-1):
 d=min(budget,aU[k]-opt[k]); assert d>=0
 opt[k]+=d;budget-=d
U=(W(opt)-W(eL))/120
assert U<F('.066278')
print('A k1 upper',float(aU[1]))
print('new prefix upper',float(U))
print('mode contributions',*[float((k+1)**5*(a-e)/120) for k,(a,e) in enumerate(zip(opt,eL))])
