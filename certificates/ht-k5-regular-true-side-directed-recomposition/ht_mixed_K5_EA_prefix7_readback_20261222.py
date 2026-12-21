from fractions import Fraction as F
from pathlib import Path
from math import isqrt,comb
import json
from hashlib import sha256
P=Path(__file__).resolve().parent
pi,hi=map(F,['3.141592653589793','3.141592653589794'])
rl,rh=map(F,['1.772453850905515','1.772453850905517'])
assert rl**2<pi and rh**2>hi
scale=256*pi*rl
raw=[]
for name,sha in [('ht_mixed_K5_E_first4_directed_B16_20261222.log','05e0ac1fcf077a071377ebc90f09c104556c4053a37779ad48009b1729f10ea3'),
 ('ht_mixed_K5_E_modes456_20261222.log','bb8a0bcfd58d0313de8484f4e13954fd993d11791fef2c4c36989dcaf913d3d5')]:
 b=(P/name).read_bytes();assert sha256(b).hexdigest()==sha
 z=json.loads(b.splitlines()[0]);assert (z['B0'],z['J0'],z['siteCells'])==(16,8,[16384]*3)
 raw+=z['modes']
eL=[scale*F(x) for x in raw]; assert len(eL)==7
aL=[scale*F(x) for x in ['.0007199839263976472','.000008827738088640726',
 '.0000007285477286824574','.00000011991151822793144','1.0070085438959970e-8','2.1319057189047225e-9','5.207458884766142e-10']]
def rt(x):
 D=10**45
 return F(isqrt(x.numerator*D*D//x.denominator)+1,D)
beta=lambda k:hi*F(comb(2*k,k)//(k+1),4**(k+1))
eU=[F('19.714')]
for k in range(1,7):
 # E/B transfer: rates (k+1/2,k+1/2,k) with B-site HS norms.
 aa=k+F(1,2)
 D=(4*aa*aa-1)**2*(4*k*k-1)
 eU.append(hi*rt(3*hi/D)*beta(k))
p=P/'ht_mixed_K5_higher_spectral_Finner_mode_resolved_tail_20261221.py'
b=p.read_bytes();assert sha256(b).hexdigest()=='a01c7374fbcdf55b4047a75a85c1b589971ebc65931c1f39cffdf9338a4afa1d'
ctx={};exec(b.decode().split('# Exact separate full-mode ceilings')[0],ctx)
A=F('1.324806965306444191')
aU=[A]+[ctx['upper'](k)*(2*k+1)*ctx['coeff'](k) for k in range(1,7)]
# Maximize weighted A contribution with both individual caps and whole sum.
opt=aL[:]; budget=A-sum(opt)
for k in range(6,-1,-1):
 d=min(budget,aU[k]-opt[k]); assert d>=0
 opt[k]+=d;budget-=d
W=lambda v:sum((k+1)**5*x for k,x in enumerate(v))
L=(W(aL)-W(eU))/120
U=(W(opt)-W(eL))/120
assert L<F(0)<U
for a,b in zip(eL,eU): assert a<=b
print('E modes 4-6 lower:',*[float(x) for x in eL[4:]])
print('prefix bounds',float(L),float(U))
