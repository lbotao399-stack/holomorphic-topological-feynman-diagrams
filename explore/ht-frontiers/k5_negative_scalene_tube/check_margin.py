from fractions import Fraction as Q
q=Q
r=q('.528'); c=q('.826'); eps=q(1,10**10); v=q('.303'); d=q('.533')
assert (1+c)/(1-c)<q('1.9')**4 and 1/q('.67')<q('1.9') and 1+c<q('1.9')**2
assert q('.67')+q('.396')>1+q('.06')
assert q('.06')/84>q('.000033') and q('.39')/84>q('.000033') and q('.67')*q('.1')/84>q('.000033')
s=q('.39'); R=q(3,2)**6/700
assert (-1+3*s-s*s)/2-R/16>q('.006')
assert (-1+3*q('.65')-q('.65')**2)/2<q('.264')
assert q('.006')*q('.0235')/(16*q('.264'))>q('.000033')
assert 2/(1-d*d)<3 and 2/(1-d)**2<10
assert ((1+d)/(1-d))**2<11 and 2*d/(1-d*d)<q('1.5')
assert 20**2*11<67**2
assert 2*(q('.528')+eps)/(1+(q('.528')+eps)**2)<q('.83')
assert 1/(1-q('.83')**2)<q('3.22')
assert 2*(10+q('1.5')*v*v*67)<39 and 39*q('3.22')<126
assert 2*r*r/(1+r)**4>q('.31')**2
assert 2*q('.31')/(1+11*v*v)>q('.30') and 126/q('.30')==420
assert q('1.36')/(1-11*eps)<q('1.37') and q('1.36')*11/(1-11*eps)<16
assert q('2.72')**2+q('.138')<8 and q('2.7')**-2<q('.138')
assert q('2.72')**2/4<2 and q('2.72')**3/4<q('5.1') and 8+q('1.5')*q('5.1')<16
assert (1+2*q('1.37'))*24*840*(1+840*eps)+2*16*12<76000
assert q('.000033')-76000*eps>q('.000025')
print("PASS full-aperture negative scalene perturbation bounds")
