"""Independent rational same-owner splice from the original pre-tail-change ledger."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
from argparse import ArgumentParser
from runpy import run_path
import sys
p=ArgumentParser();p.add_argument('K',type=int,nargs='?',default=8);a=p.parse_args(); K=a.K
assert K in (8,12)
d=Path(__file__).resolve().parent
p0=d/'ht_mixed_K5_higher_modes_exact_tail_constant_elementary_20261221.py'
p1=d/'ht_mixed_K5_higher_modes_exact_tail_constant_20261221.py'
assert sha256(p0.read_bytes()).hexdigest()=='f38c76c10e81f211bb1c546825b082c11be5af620e3b314952366ff51b41660c'
assert sha256(p1.read_bytes()).hexdigest()=='912b532848f8667515d17c6edb1eb893383b97672561f3b2e575ad6b7deae45a'
orig_args=sys.argv[:]
sys.argv=[str(p0)]
new=run_path(str(p0))
sys.argv=[str(p1),'128']
old_const=run_path(str(p1))
sys.argv=orig_args
C=F('.165429026084514829214496')
assert old_const['L']<=new['lo']<=new['hi']<=old_const['U']
assert new['hi']<=C<old_const['U']
p=d/'ht_mixed_K5_higher_spectral_Finner_mode_resolved_tail_20261221.py'
z=p.read_bytes()
assert sha256(z).hexdigest()=='a01c7374fbcdf55b4047a75a85c1b589971ebc65931c1f39cffdf9338a4afa1d'
ctx={};exec(compile(z.decode().split('# Exact separate full-mode ceilings')[0],str(p),'exec'),ctx)
U=ctx['upper'];cf=ctx['coeff']
cap=lambda k:U(k)*(2*k+1)*cf(k)
old=sum((cap(j) for j in range(4,48)),F(0))+U(48)
ratie=lambda x,D:F(-((-x.numerator*D)//x.denominator),D)
def fmt(x,D=10**18):
 k=x*D;assert k.denominator==1
 return f'{k.numerator//D}.{k.numerator%D:018d}'
prior=F('.000861444198764'); assert ratie(old,10**15)==prior
# Exponent identity: 4A+9B/2 = (17/4)(A+B)+(1/4)(B−A).
assert F(17,4)-F(1,4)==4 and F(17,4)+F(1,4)==F(9,2)
assert F(17,4)-F(1,2)==F(15,4)
tail=C/16*sum(((K+F(1,2)-sg*F(13,4)-1)**-4-(K+F(1,2)-sg*F(13,4)+1)**-4 for sg in (-1,1)),F(0))
active=ratie(sum((cap(k) for k in range(4,K)),F(0))+tail,10**18)
assert active==F({8:'.000811315116367944',12:'.000844686603166637'}[K])
fixed=sum(map(F,['1.19222125016237','.02859991405618950','.03388437320351078',
                 '.00302209298225','.000117568017020512','18.75209428870560']))
print('K',K,'new global >=K upper',fmt(ratie(tail,10**18)),'complete >=4 upper',fmt(active))
print('direct replacement reduction from ORIGINAL higher addend',fmt(prior-active))
for name,old_tot,d1,d2 in [
 ('four-direct',F('20.076951383094440247'),F('.036842695096826677'),F('.029307756671908778')),
 ('old-direct',F('20.077068509026414192'),F('.036867173661350'),F('.02940040403935940'))]:
 more=fixed+d1+d2
 assert more+prior==old_tot
 new=more+active
 print(name,'exact outward sum',fmt(new),'strict bound',fmt(new+F(1,10**18)))
