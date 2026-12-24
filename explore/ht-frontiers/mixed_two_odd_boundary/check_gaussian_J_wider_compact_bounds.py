
from fractions import Fraction as F
D = F(0)
s = F(0)
for t in [F(1,8), F(1,4), F(1,2)]:
    R = t/20
    angular = F(0)
    for j in range(16):
        u, v = F(j,16), F(j+1,16)
        d0 = min(u*(1-u), v*(1-v))
        M = max((1-2*u)**2, (1-2*v)**2)
        q = R/(R+d0)
        A = ((F(1,2)+v)**5-(F(1,2)+u)**5)/5
        angular += A*((1-q)+(1-4*R)*(1-q*M))/2
    D += angular*(2-4*R)*((1+s)**(-4)-(1+t)**(-4))/4
    s = t
assert D == F(6392454420356067251369835524201482180364821,
              14797661244352692664220095159042375680000000)
assert D > F(43,100)
assert -D/2 + F(9,160) + F(9,80) < -F(9,200)


from fractions import Fraction as F
D = s = F(0)
for it in [1,2,3,4,6,8,12,16,24,32,48]:
    t = F(it,32)
    R = t/5
    angular = F(0)
    for j in range(32):
        u,v = F(j,32),F(j+1,32)
        d0 = min(u*(1-u),v*(1-v))
        m2 = max((1-2*u)**2,(1-2*v)**2)
        q = R/(R+d0)
        A = ((F(1,2)+v)**5-(F(1,2)+u)**5)/5
        angular += A*((1-q)+max(0,1-4*R)*(1-q*m2))/2
    D += angular*(2-4*R)*((1+s)**(-4)-(1+t)**(-4))/4
    s = t
assert D > F(2,5)
assert F(1,5) < F(9,20)**2
assert -D/2 + F(9,80) < -F(7,80)


print('PASS: both exact directed Gaussian Dflat bounds')
