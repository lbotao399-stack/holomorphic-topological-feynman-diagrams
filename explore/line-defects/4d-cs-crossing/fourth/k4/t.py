"""Exact terminal calculations on the two faces of t=0."""
import json
from pathlib import Path
import sympy as sp

from swap import x, y, z, s, v, t, G, Q, Y

T = G.diff(t)
pi = sp.pi


def check_basis():
    a, b, c, d = sp.symbols('a b c d', positive=True)
    p = 3*s*v**2*x*z*(v+x)*(7*s*x+11*s*z-14*x*z)
    M = a*b*c*d
    subs = {t: 0, y: 0, x: 1/a, z: 1/b, s: 1/c, v: 1/d}
    assert sp.cancel(M*G.subs(subs)-a-b-c-d) == 0
    assert sp.cancel(M*Y.subs(subs)-(a+b)*(c+d)) == 0
    assert sp.cancel(M*T.subs(subs)-(a+d)*(b+c)) == 0
    assert sp.cancel((p/Q).subs(subs)*M**2-(33*a+21*b-42*c)) == 0
    return 3*(pi**2/2-4)


def check_change():
    def face(p):
        return sp.expand(p.subs({t: 0, z: 0, s: 1-v}))
    assert face(Y) == x
    assert face(G) == sp.expand(x*(y+v*(1-v)))
    D, K, J = y+1-v, y+v*(1-v), y+v
    assert sp.expand(face(T)-D*x-K) == sp.expand(D*J-K-y**2) == 0
    # Rationalization of dx/((x+J)*sqrt(x*(D*x+K))).
    a = sp.Symbol('a')
    x0 = K*a*a/(D*(1-a*a))
    assert sp.cancel(x0.diff(a)**2/((x0+J)**2*x0*(D*x0+K))
                     -4*D/(D*J-a*a*y*y)**2) == 0
    r, L = sp.symbols('r L', positive=True)
    C = 1-r**2
    h0 = {y: L**2-L*r, v: L*r}
    assert sp.cancel(K.subs(h0)-L**2*C) == 0
    jac = sp.Matrix(list(h0.values())).jacobian((L, r)).det()
    assert jac == 2*L**2
    pre = 2*v**2*(8*(1-v)**2-(1-v)*v-15*(1-v)*y-v*y)/K**3
    density = 4*r**2/C**3*(8/L**3-2*r/L**2-(5*r**2+15)/L+14*r)
    assert sp.cancel(jac*pre.subs(h0)/L-density) == 0
    return r, L, C, density


def primitives():
    r, L, C, density = check_change()
    d = L**2-2*r*L+1
    F = 4*r**2/C**3*(-4/L**2+2*r/L+14*r*L)
    H = -20*r**3/(L*C**2)
    assert sp.cancel(F.diff(L)+H.diff(r)-density) == 0
    phi = sp.asinh((L-r)/sp.sqrt(C))
    assert sp.cancel(phi.diff(L)**2-1/d) == 0
    assert sp.cancel(phi.diff(r)/phi.diff(L)-(L*r-1)/C) == 0
    both = ((F+H/r**2).subs(L, 1/r)-F-H*(L*r-1)/C)*C**3
    assert sp.cancel(both-20*r**2*(C-3*r*(L-r))-d*(4*r**3/L+16*r**2/L**2)) == 0
    assert sp.cancel(d/L-(L-r)+r-1/L) == 0
    assert sp.cancel(d.subs(L, 1/L)*L**2-d) == 0
    f = sp.Symbol('f')
    A = 12*r**2*(1-r)*(3+2*r)/C**3
    B = 4*r*(1-r)*(4-14*r)/C**3
    X = sp.Symbol('X')  # sqrt(1-r**2)
    delta = X*(1/r-1)
    inner = 20*r**2*(C*f-3*r*delta)+(4*r**3+16*r**2)*(delta+(1-r)*f)
    assert sp.cancel(inner/C**3-A*f-B*X) == 0
    R = (21*r*r+33*r+6)/(2*(1-r)*(1+r)**2)-3
    assert sp.cancel(R.diff(r)-27/(2*C)-A) == R.subs(r, 0) == 0
    m = sp.Symbol('m', positive=True)
    rr = (1-m**2)/(1+m**2)
    V = 23*m**3/4-133*m/4-5/(2*m)
    assert sp.cancel((R/r+B*C).subs(r, rr)*rr.diff(m)*(1+m*m)/(2*m)-V.diff(m)) == 0
    assert V.subs(m, 1) == -30
    assert sp.series(R.subs(r, rr)*2*sp.atanh(m)+V-5/m, m, 0, 1).removeO() == 0
    # Uniform boundary substitution. Expand the analytic odd function after clearing m^2.
    b = sp.Symbol('b', nonnegative=True)
    edge_L = rr+4*m*m*b/(rr*(1+m*m)**2)
    edge_phi = sp.asinh(2*m*b/(rr*(1+m*m)))
    H0 = H.subs({r: rr, L: edge_L})*edge_L.diff(b)
    lead = sp.series(H0*edge_phi, m, 0, 1).removeO()
    assert sp.cancel(lead+10*b/m) == 0
    assert sp.integrate(lead, (b, 0, 1)) == -5/m
    return 30-27*pi**2/8


if __name__ == "__main__":
    iy, iz = check_basis(), primitives()
    it = sp.expand(-iy-iz)
    assert it == 15*pi**2/8-18
    receipt = dict(ty=str(iy), tz=str(iz), t=str(it))
    Path(__file__).with_suffix('.json').write_text(json.dumps(receipt, indent=1)+'\n')
    print(receipt)
