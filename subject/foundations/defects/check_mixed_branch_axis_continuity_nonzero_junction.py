import sympy as S
import mpmath as mp
from itertools import product

a,b,d,x,u,A,h_a,h_b,p,q,D_a,D_b,D_d=S.symbols("a b d x u A h_a h_b p q D_a D_b D_d", nonzero=True)
h_d=(-a*h_a-b*h_b)/d
for sigma in (-1,1):
    z_a,z_b,z_d=A-x,A-u,x-sigma*u
    F_a,F_b,F_d=z_a*D_a/a,z_b*D_b/b,z_d*D_d/d
    # Contract over sorted (b,a,d), relative Ward signs absorbed by hol minor.
    e_b=-q
    e_a=p
    e_d=-sigma*q-p
    full=e_b*h_b*F_a*D_b*F_d+e_a*h_a*D_a*F_b*F_d+e_d*h_d*F_a*F_b*D_d
    resonant=full.subs(p,-sigma*q)
    paired=-sigma*q*D_a*D_b*F_d*(h_a*z_b/b+sigma*h_b*z_a/a)
    assert S.factor(resonant-paired)==0
    trade=-sigma*q*(-h_d*z_d/z_a*F_a*F_b*D_d+
        h_b*((sigma-1)*A-sigma*z_d)/z_a*F_a*D_b*F_d)
    assert S.factor(paired-trade)==0
    correction=(p+sigma*q)*(h_a*D_a*F_b*F_d-h_d*F_a*F_b*D_d)
    assert S.factor(full-resonant-correction)==0

mp.mp.dps=35
for ex in (1,3,10,100):
    q0=mp.mpf(10)**(-ex)
    # Exact elementary integral bounds for the inactive derivative and split correction.
    l=mp.log(1/q0)
    pre=q0*(l+l*l/2)
    post=q0
    assert pre+post<=q0*(1+l)**2
    assert q0*(1+l)<2
print("Both image signs: exact phase splitting and resonant time-slot trades passed.")
print("Far-tail integral bookkeeping passed at four scales.")
