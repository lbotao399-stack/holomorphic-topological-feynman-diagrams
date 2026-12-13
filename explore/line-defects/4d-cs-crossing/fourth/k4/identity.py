"""Both opposite-minor divergence identities, all faces, and full perpendicular matrix."""
import json
from itertools import permutations
from pathlib import Path

import sympy as sp

from swap import x, y, z, s, v, t, G, Q, W, Y, Z, a, b, p1, p2, summands

DIR = Path(__file__).resolve().parent
T = G.diff(t)
b0 = s*Q+v*y
L = (x+v)*y*(y**2*Y**2/6+y*Y*(p1+p2)/2+p1*p2)
cross = 2*v*z**3*a*b0/3
t_normal = x**2*v**2*(x*s**2+v*z**2+3*(x+v)*s*z)
flip = {x: v, v: x, s: z, z: s}
exchange = {x: s, s: x, y: t, t: y}


def check_common():
    assert sp.expand(Z-b-b0) == 0
    assert sp.expand(T*Z-b0*b0-G*Q) == 0
    for u in (G, Q, Y, T):
        assert sp.expand(u.xreplace(flip)-u) == 0
    for u, w in ((G, G), (Q, W), (Y, T), (a, b0), (Z, Z)):
        assert sp.expand(u.xreplace(exchange)-w) == 0
    assert Y.diff(z) == W and T.diff(z) == Q
    assert sp.expand(T-((s+z+v+x)*Q-(v+x)**2)) == 0


def certificate(name, coordinates, denominators, powers, rhs, numerators, normal):
    # denominators are the four tree polynomials G,Q,Y,T (or their t-face limits).
    data = json.loads(DIR.joinpath(name+'-field.json').read_text())
    assert tuple(data['variables']) == tuple(map(str, coordinates))
    poly = lambda h: sp.Poly(h, *coordinates, domain=sp.QQ)
    polynomials = list(map(poly, denominators))
    assert all(c > 0 for p in polynomials for c in p.coeffs())
    field = [sp.Poly.from_dict({tuple(map(int, key.split())): sp.Rational(c, data['scale'])
                                for key, c in row.items()}, *coordinates, domain=sp.QQ)
             for row in data['terms']]
    assert len(field) == len(coordinates)
    for edge, f in zip(coordinates, field):
        assert f.is_homogeneous and f.total_degree() == 13-len(field)
        assert f.eval(edge, 0).as_expr() == sp.expand(normal.get(edge, 0))
    # Log derivative of the common denominator G^3 Q sqrt(YT).
    prod = sp.prod(polynomials)
    left = 2*prod*sum(f.diff(q) for f, q in zip(field, coordinates))
    for m, p in zip((6, 2, 1, 1), polynomials):
        left -= m*prod.exquo(p)*sum(f*p.diff(q) for f, q in zip(field, coordinates))
    right = poly(rhs)
    assert left == right
    # Prefix minima, for every order and each restricted face.
    full = (1 << len(field))-1
    def degrees(m):
        out = [0]
        for power in m:
            out += [i+power for i in out]
        return out
    mins = []
    for p in polynomials:
        table = list(map(degrees, p.monoms()))
        target = list(map(min, zip(*table)))
        for order in permutations(range(len(field))):
            chain = [sum(1 << i for i in order[:j]) for j in range(1, len(field))]
            assert any(all(row[j] == target[j] for j in chain) for row in table)
        mins.append(target)
    records = []
    for mask, p in [(1 << i, f) for i, f in enumerate(field)]+[(0, poly(h)) for h in numerators]:
        margins = []
        for monomial in p.monoms():
            deg = degrees(monomial)
            for B in range(1, full):
                b = 2*(B.bit_count()+deg[B]-bool(mask & B))
                b -= sum(m*row[B] for m, row in
                         zip((6, 2, 1, 1) if mask else powers, mins))
                if mask == B and deg[B] == 0:
                    assert b == 0
                else:
                    assert b > 0
                    margins.append(b)
        records.append(dict(component=mask, terms=len(p.terms()), tests=len(margins),
                            minimum_twice_excess=min(margins)))
    return dict(field_size=sum(len(f.terms()) for f in field), cleared_size=len(left.terms()),
                support=records)


def divergences():
    rhs = 6*G*Q*T*(L+cross+(L+cross).xreplace(flip))
    nt = -2*v**2*x**2*(-s**2*x-2*s*v*x-3*s*v*z+2*v*x*z)
    assert sp.expand((nt+nt.xreplace(flip))/2-t_normal) == 0
    first = certificate(
        'identity', (x, y, z, s, v, t), (G, Q, Y, T), (6, 2, 3, 1), rhs,
        (L, cross, L.xreplace(flip), cross.xreplace(flip)),
        {x: t**2*v**2*(90*s*v*y+249*s*v*z+90*s*y**2+90*v*y**2-371*v*y*z-72*v*z**2)/10,
         v: -3*s*t**2*x**2*(2*s*x+89*x*z+15*y**2)/10, t: nt})
    second = certificate(
        't', (x, y, z, s, v), tuple(g.subs(t, 0) for g in (G, Q, Y, T)),
        (6, 2, 1, 1), (2*G*Q*Y*T*t_normal).subs(t, 0), (t_normal,),
        {y: 3*s*v**2*x*z*(v+x)*(7*s*x+11*s*z-14*x*z),
         z: v**2*x**3*y*(8*s**2-s*v-15*s*y-v*y)})
    return dict(opposite=first, t=second)


def result():
    pi, zeta, R = sp.pi, sp.zeta(3), sp.Rational
    I_xv = 15*pi**4/16-4*pi**2-49*zeta/4-R(81, 2)
    I_t = 15*pi**2/8-18
    integral = sp.expand(-(I_xv+I_t)/6)
    assert integral == -5*pi**4/32+49*zeta/24+17*pi**2/48+R(39, 4)
    # Sum of the insertion slots at fixed opposite correlations.
    left, right, lower, upper, J = sp.symbols('l r m n J')
    mass = 1/(4*pi**2)-R(1, 48)
    A0 = (1-left)*(1-lower)
    B0 = ((1-left)*(lower+upper)+(1-lower)*(left+right))/2
    C0 = (1-left)*(1-upper)
    opposite = (left*upper+right*lower)/2
    mirror = lambda h: h.xreplace({left: right, right: left, lower: upper, upper: lower})
    assert sp.expand((A0+mirror(A0))/2+(B0+mirror(B0))/2+opposite-1) == 0
    D0 = (left+right)*(lower+upper)
    assert sp.expand(A0+mirror(A0)+2*(B0+mirror(B0))+C0+mirror(C0)+D0-4) == 0
    A, B, C = sp.symbols('A B C')
    D = mass-2*A-4*B-2*C
    corr = mass-4*A-4*B
    L0 = integral-16*pi**2*corr/3
    u = -2*A+3*J/(16*pi**2)-5*pi**2/256-7*zeta/(64*pi**2)+R(23,384)+45/(32*pi**2)
    v0 = (4*B-2*C-D+9*J/(16*pi**2)-3*L0/(8*pi**2)-15*pi**2/128+
          7*zeta/(16*pi**2)+R(1, 3)+61/(8*pi**2))
    assert sp.expand(v0-3*u) == 0
    assert summands()['u'] == '0'
    N = sp.Symbol('N')
    p = N**3/64+N/48-7/(24*N)-1/(6*N**3)
    i = -3*N**2/64+R(13, 96)+7/(24*N**2)+1/(24*N**4)
    assert sp.expand(p-N*(N**2-4)*(3*N**4+16*N**2+8)/(192*N**4)) == 0
    return dict(combined=str(integral), u=0, v=0, perpendicular=dict(P=str(p), I=str(i)))


if __name__ == '__main__':
    check_common()
    record = divergences()
    record.update(result())
    DIR.joinpath('identity.json').write_text(json.dumps(record, indent=1)+'\n')
    print(record['perpendicular'])
