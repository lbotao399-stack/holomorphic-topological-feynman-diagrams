from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
here=Path(__file__).parent
code=(here/'ht_mixed_K5_finite_spare_integer_replay_20261221.py').read_bytes()
assert sha256(code).hexdigest()=='375223870bc6a8f52dd7ae19047d360b813faee338c20366f0c889aad4ed4400'
exec(code.decode().split('for h,eta,d,elo in')[0])
a0=F('.000255664'); b0=F('.00019175'); pi_hi=F('3.141592653589794')
p=pi_hi/(2*64*128)
assert pi_hi/(2*48*128)<a0 and p/(1-p*p/2)<b0
assert 1-(b0/a0)**2*(1-a0*a0)<F(4,9)
a,b,e=map(Q,[a0,b0,'.018'])
C=2*fourth(Q('.45'),5); P=128*root(pi)
low=P*C*2*(a*root(a)-b*root(b))/3*(e*e*(logInv(e)+Q('.5'))/s2)
K=(3/(2*e)-2+e/2-logInv(e))/s2
high=P*C*2*s2*fourth(Q(5),3)*K*(a**3-b**3)/3
spare=upper(b,Q('.014'),Q('.019'))
assert show(low+high,True)=='0.000000443803405614'
assert show(spare,True)=='0.000130139970349801'
assert show(spare+low+high,True)=='0.000130583773755414'
strips=F(show(spare+low+high,True)); rem=list(map(F,[
 '1.23926978416218','.02859991405618950','.036867173661350','.02940040403935940',
 '.03388437320351078','.00302209298225','.000861444198764','18.75209428870560']))
u=sum(rem,strips)
assert u==F('20.124130058782959094')<F('20.12413005878296')
print('low retained',show(low,True),'high retained',show(high,True),
      'band',show(low+high,True),'physical spare',show(spare,True),
      'terminal',str(strips),'fixed upper',str(u))
