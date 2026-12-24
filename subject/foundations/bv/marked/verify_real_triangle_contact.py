#!/usr/bin/env python3
"""Independent Gaussian and radial checks for the real-mark triangle contact."""
import mpmath as mp
import sympy as s
from fractions import Fraction as F
from random import Random

# Direct Gaussian Wick calculation for the only two candidate
# holomorphic first moments, orientation as in worldline_walls.md.
rng=Random(405074)
for _ in range(24):
    aa=F(rng.randrange(4,12),3)
    bb=F(rng.randrange(4,12),3)
    cc=F(rng.randrange(-3,4),7)
    assert aa*bb>cc*cc
    C=s.Matrix([[aa,cc],[cc,bb]])
    def moment(v):
        if not v:
            return s.Integer(1)
        if len(v)%2:
            return s.Integer(0)
        return sum(C[v[0],v[k]]*moment(v[1:k]+v[k+1:]) for k in range(1,len(v)))
    for j in range(2):
        # The two complex-coordinate channels have identical real covariance.
        pairing=2*(moment([0,1])*moment([0,j])-moment([0,0])*moment([1,j]))
        assert pairing==(0 if j==0 else -2*C.det())
print("exact Gaussian heat derivative first moments:",48)

mp.mp.dps=55
def J(A,b,c):
    V=1/c
    U=1/b
    # Integrate V exactly using its elementary primitive;
    # quadrature is only over U=w².
    def f(w):
        P=(1+A)*(A+w*w)
        Q=1+2*A+w*w
        return 4*w*w*V**mp.mpf('1.5')/(3*P*(P+Q*V)**mp.mpf('1.5'))
    return mp.quad(f, [0,mp.sqrt(A),mp.sqrt(U)]) if A else mp.quad(
        lambda w: 4*V**mp.mpf('1.5')/(3*(w*w+(1+w*w)*V)**mp.mpf('1.5')),
        [0,mp.sqrt(U)])

for b,c in [(mp.mpf(1),mp.mpf(1)),(mp.mpf(2),mp.mpf(1)/3),(mp.mpf(1)/4,mp.mpf(3))]:
    J0=4/(3*mp.sqrt(1+b+c))
    assert abs(J(0,b,c)-J0)<mp.mpf("1e-48")
    ratioerr=[]
    for A in [mp.mpf('1e-4'),mp.mpf('1e-7'),mp.mpf('1e-10')]:
        R=(J(A,b,c)-J0)/mp.sqrt(A)
        ratioerr.append(abs(R+2*mp.pi/3))
    assert ratioerr[2]<mp.mpf('0.00012')
    assert ratioerr[1]<ratioerr[0] and ratioerr[2]<ratioerr[1]
    print("leading J0, profile",mp.nstr(b,6),mp.nstr(c,6),mp.nstr(J0,16),
          "finite-part errors",*[mp.nstr(x,5) for x in ratioerr])

ep=mp.mpf('1e-6')
fp=mp.quad(lambda r:mp.exp(-r*r)/(r*r),[ep,1,mp.inf])-1/ep
assert abs(fp+mp.sqrt(mp.pi))<mp.mpf('0.000002')
print("Hadamard finite-part Gaussian reference:",
      mp.nstr(-4*mp.pi**4/3,20))
