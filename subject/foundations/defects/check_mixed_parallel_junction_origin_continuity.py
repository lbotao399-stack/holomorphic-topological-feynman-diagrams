import sympy as S
a,b,d,x,u,A,h_a,h_b,p,q,D_a,D_b,D_d=S.symbols("a b d x u A h_a h_b p q D_a D_b D_d", nonzero=True)
h_d=(-a*h_a-b*h_b)/d
for sigma in (-1,1):
    z_a,z_b,z_d=A-x,A-u,x-sigma*u
    F_a,F_b,F_d=z_a*D_a/a,z_b*D_b/b,z_d*D_d/d
    full=-q*h_b*F_a*D_b*F_d+p*h_a*D_a*F_b*F_d+(-sigma*q-p)*h_d*F_a*F_b*D_d
    at_zero=full.subs(p,0)
    bracket=-q*D_b*D_d*F_a*(h_b*z_d/d+sigma*h_d*z_b/b)
    assert S.factor(at_zero-bracket)==0
    trade=-q*(-h_a*z_a/z_b*D_a*F_b*F_d+
        h_d*((sigma-1)*A+z_a)/z_b*F_a*F_b*D_d)
    assert S.factor(bracket-trade)==0
    assert S.factor(full-at_zero-p*(h_a*D_a*F_b*F_d-h_d*F_a*F_b*D_d))==0

rho,t,z=S.symbols("rho t z", positive=True)
assert S.simplify((rho*z)/S.sqrt(rho**2*t)-z/S.sqrt(t))==0
print("Both image signs: exact p=0 triple contraction, slot trades, phase splitting.")
print("Exact real form scale variable invariant.")
