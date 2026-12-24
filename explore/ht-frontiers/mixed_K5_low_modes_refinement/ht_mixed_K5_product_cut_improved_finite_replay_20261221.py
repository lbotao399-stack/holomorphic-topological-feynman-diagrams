from pathlib import Path
from hashlib import sha256
base=Path(__file__).with_name('ht_mixed_K5_finite_spare_integer_replay_20261221.py').read_bytes()
assert sha256(base).hexdigest()=='375223870bc6a8f52dd7ae19047d360b813faee338c20366f0c889aad4ed4400'
exec(base.decode().split('for h,eta,d,elo in')[0])
for ks,es,etas,ds,cap in [
 ('.0001','.08','.040','.055','.00321'),
 ('.00001','.0625','.016','.024','.000264'),
 ('.000001','.0625','.007','.012','.0000253'),
]:
 k,e,eta,d=map(Q,(ks,es,etas,ds))
 D0=Q(161);A=Q('.354');C=Q('.380');E=Q('.485')
 Le=logInv(e); Lk=Q(Fraction(7*(len(ks)-2),3))
 lo_x=D0*(A*k*e*(Q('1.5')+Le)+(2*C/3)*k*root(k)*root(e)*(5+2*Le)+E/2*k*k*(Q('.5')+Lk+Lk*Lk/2))
 hi_x=upper(k/e,eta,d)
 ans=lo_x+hi_x
 assert ans.h<Q(cap).l
 print(ks,show(lo_x,True),show(hi_x,True),show(ans,True),cap)
