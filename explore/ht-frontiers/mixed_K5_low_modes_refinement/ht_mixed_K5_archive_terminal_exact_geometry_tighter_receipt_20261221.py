from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
here=Path(__file__).parent
p=here/'ht_mixed_K5_finite_spare_integer_replay_20261221.py'
s=p.read_bytes()
assert sha256(s).hexdigest()=='375223870bc6a8f52dd7ae19047d360b813faee338c20366f0c889aad4ed4400'
exec(s.decode().split('for h,eta,d,elo in')[0])
pi_hi=F(22,7); h=F(4,15625)
theta=pi_hi/(2*48*128); psi=pi_hi/(2*64*128)
assert theta<h and psi/(1-psi**2/2)<h
charge=upper(Q(h),Q('.016'),Q('.022'))
ceiling=F('.000178859628634780')
assert charge.h<Q(ceiling).l
assert show(charge,True)=='0.000178859628634780'
parts=list(map(F,['1.23926978416218','.02859991405618950','.036867173661350',
                  '.02940040403935940','.03388437320351078','.00302209298225',
                  '.000861444198764','18.75209428870560']))
full=sum(parts,ceiling)
assert full == F('20.12417833463783846') < F('20.12417833463784')
print('terminal',show(charge,True),'positive whole upper',full, '<20.12417833463784')
