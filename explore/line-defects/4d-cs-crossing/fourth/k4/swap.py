"""Exact K4 polynomial divergence, boundary tests and half-integer telescoping."""
from itertools import permutations
import json
from pathlib import Path

import sympy as sp

HERE = Path(__file__).resolve().parent
x, y, z, s, v, t = edges = sp.symbols("x y z s v t")
Q, W = x+y+v, s+t+v
G = sp.Matrix([[Q, -v, -x], [-v, W, -t], [-x, -t, x+z+t]]).det()
Y, Z, S = [G.diff(u) for u in (y, z, s)]
a, b = x*W+t*v, t*Q+v*x
b1 = v*(t+z+x)+t*x
p1, p2 = s*b1, z*a
FJ = v*y*(y**2*Y**2/6+y*Y*(p1+p2)/2+p1*p2)
minus = v*z**3*a*Z/3
plus = x*s**3*b1*b/3
F = FJ+minus-plus
R = sp.Rational


def algebra():
    assert sp.expand(Y*Z-a*a-G*W) == sp.expand(S*Z-b*b-G*Q) == 0
    assert sp.expand(G-y*Y-p1-p2) == 0
    assert sp.cancel((z**3/G**3).diff(z)-3*z**2*(G-z*Z)/G**4) == 0
    assert Y.diff(z) == W and S.diff(z) == Q
    left = v*z**3*a
    right = v*z**3*b
    swap23 = {y: s, s: y, v: x, x: v}  # vertices 2,3
    # For exchanging the lines, the actual edge substitution exchanges x,t.
    swap23 = {y: s, s: y, x: t, t: x}
    swap13 = {s: z, z: s, x: v, v: x}
    assert sp.expand(left.xreplace(swap23)-right) == 0
    assert sp.expand(Y.xreplace(swap23)-S) == 0
    assert sp.expand((left*b).xreplace(swap13)-3*plus) == 0
    for p in (G, Q, Y):
        assert sp.expand(p.xreplace(swap13)-p) == 0
    assert sp.expand(S.xreplace(swap13)-Z) == 0


def polynomial(expr):
    return sp.Poly(expr, *edges, domain=sp.QQ)


def divergence(filename, numerator):
    data = json.loads(HERE.joinpath(filename).read_text())
    assert tuple(data['variables']) == tuple(map(str, edges))
    P = [sp.Poly.from_dict({tuple(map(int, key.split())): R(c, data['scale'])
                            for key, c in row.items()}, *edges, domain=sp.QQ)
         for row in data['terms']]
    assert len(P) == len(edges) and all(p.is_homogeneous and p.total_degree() == 7 for p in P)
    assert all(p.total_degree() == 7 for p in P)
    det, q, h, k = map(polynomial, (G, Q, Y, Z))
    prod = det*q*h*k
    div = sum(p.diff(u) for u, p in zip(edges, P))
    diff = lambda R: sum(R.diff(e)*p for e, p in zip(edges, P))
    lhs = (2*prod*div-6*q*h*k*diff(det)-2*det*h*k*diff(q)
           -det*q*k*diff(h)-det*q*h*diff(k))
    rhs = 6*det*q*k*polynomial(numerator)
    assert lhs == rhs
    return P, len(lhs.terms())


def normals(P):
    values = {
        x: -6*t**2*v**2*y**2*z,
        t: -R(2, 3)*s*v**2*x*(7*s*v*(x+z)+(7*s+10*v)*x**2),
        v: -R(2, 3)*s*t**2*x**2*(-23*s+44*y)*(x+y)
    }
    for u, p in zip(edges, P):
        assert p.eval(u, 0).as_expr() == sp.expand(values.get(u, 0))


def check_faces(P, numerators):
    full = (1 << 6)-1
    den = [polynomial(f) for f in (G, Q, Y, Z)]
    assert all(c > 0 for p in den for c in p.coeffs())
    def degrees(m):
        out = [0]
        for i in m:
            out += [x+i for x in out]
        return out
    def minimum(p):
        return tuple(min(col) for col in zip(*(degrees(m) for m in p.monoms())))
    mins = [minimum(p) for p in den]
    for p, goal in zip(den, mins):
        vals = [degrees(m) for m in p.monoms()]
        for word in permutations(range(6)):
            prefixes = [sum(1 << j for j in word[:i]) for i in range(1, 6)]
            assert any(all(row[i] == goal[i] for i in prefixes) for row in vals)
    def margin(mask, field, num):
        g, q, y, z = (col[mask] for col in mins)
        return (2*(mask.bit_count()+num[mask]-g*3-q-bool(mask & field))
                - (1 if field else 3)*y-z)
    record = []
    for i, p in [(1 << j, p) for j, p in enumerate(P)]+[(0, polynomial(f)) for f in numerators]:
        values = []
        for m in p.monoms():
            d = degrees(m)
            for mask in range(1, full):
                b = margin(mask, i, d)
                if mask == i and not d[i]:
                    assert b == 0
                else:
                    assert b > 0
                    values.append(b)
        record.append(dict(mask=i, terms=len(p.monoms()), tests=len(values), twice_margin=min(values)))
    return record


def transforms():
    # Ordinary positive Jacobians in the three boundary charts.
    u, d, r, h, l, m, j, k, p = sp.symbols("u d r h l m j k p")
    jac = lambda cols, pars: sp.factor(sp.Matrix(cols).jacobian(pars).det())
    assert sp.cancel(jac([d/(1-u), d/u], (d, u))+d/(u*(1-u))**2) == 0
    # t face. W=v/u, z=x(1-h)/h and Q=1.
    assert sp.cancel(jac([v/u-v, x*(1-h)/h], (u, h))-v*x/(u*h)**2) == 0
    # x face. mu=m, lambda=l, a=j, b=k in swap.md.
    # t=W*l, W=v/m and z=t*(1-h)/h.
    assert sp.cancel(jac([v*(1-m-l)/m, v*l/m, v*l*(1-h)/(m*h)],
                         (m, l, h))-v**3*l/(m**4*h**2)) == 0
    assert sp.cancel(jac([m*v, l*h], (v, h))-m*l) == 0
    odds = [j*m/(1+j*m), k*p/m/(1+k*p/m), m/(1+m), p/m/(1+p/m)]
    # Here j,k,m,p denote alpha,beta,m,w in the second change.
    a0, b0, mu, lam = odds
    assert sp.cancel(a0*b0/((1-a0)*(1-b0))-j*k*p) == 0
    assert sp.cancel(1-a0/mu-(1-j)/(1+j*m)) == 0
    assert sp.cancel(1-b0/lam-(1-k)/(1+k*p/m)) == 0
    # Check all three rational kernels including powers, after squaring.
    def kernel(edge, num, subs, jacobian):
        vals = [sp.factor(h.subs(edge, 0).subs(subs, simultaneous=True))
                for h in (G, Q, Y, Z, num)]
        g0, q0, y0, z0, n0 = vals
        return sp.factor(n0**2*jacobian**2/(g0**6*q0**2*y0*z0))
    vi = kernel(v, s*t**2*x**2*(-23*s+44*y)*(x+y),
                {s: d/(1-u), t: d/u, y: 1-x}, d/(u*(1-u))**2)
    assert sp.factor(vi-(x**2*(-23*d+44*(1-x)*(1-u)))**2 /
                     ((x+d+z-x*x)**6*(x+d+z))) == 0
    ti = kernel(t, s*v**2*x*(7*s*v*(x+z)+(7*s+10*v)*x**2),
                {s: v/u-v, y: 1-x-v, z: x*(1-h)/h}, v*x/(u*h)**2)
    assert sp.factor(ti-h*(v*(1-u)*(7*(1-u)*v+(7+3*u)*x*h))**2 /
                     (x*(1-u*v)*(1-u*v-x*h)**6)) == 0
    xi = kernel(x, t**2*v**2*y**2*z, {v: j/m, y: 1-j/m, t: j*l/m**2,
                s: j*(1-m-l)/m**2, z: j*l*(l-k)/(k*m**2)}, j**3*l**2/(m**8*k**2))
    assert sp.factor(xi-j*k*((1-j/m)**2*(1-k/l)/(m*l))**2 /
                     ((1-j)*(1-k)*(1-j-k)**6)) == 0


def summands():
    k, H, Z = sp.symbols("k H Z")
    c = (k+R(1, 2))*(k-R(1, 2))/2
    ix = c/(k*(k+1))*(Z/(k*(k+1))-(1/k**2-1/(k+1)**2)/2)
    dm, d, dp = (H-1/k)/(k-1), H/k, (H+1/(k+1))/(k+1)
    it = c*(7*(dm-2*d+dp)/((k-1)*k)+(7*(d-dp)+3*(dm-d-1/(k*(k+1))))/(k*(k+1)))
    iv = c*(22/(k**2*(k+1)**2)-23/((k+1)**2*(k-1)*k))
    total = 2*ix+2*(it+iv)/9
    primitive = (7*(H-1)/(12*(k-1)**2)+(16*H-61)/(72*(k-1))
                 +(16*H+36*Z-109)/(72*k)-(14*H+18*Z+37)/(24*k**2)+3/(8*k**3))
    rest = (8*H+6*Z+15)/(12*k**2)-1/(4*k**3)
    nxt = lambda f: f.subs({k: k+1, H: H+1/(k+1), Z: Z-1/k**2}, simultaneous=True)
    assert sp.cancel(total-primitive+nxt(primitive)-rest) == 0
    pi, zeta = sp.pi, sp.zeta(3)
    edge = sp.expand((nxt(primitive)-rest).subs({k: R(1, 2), Z: pi**2/2}))
    assert edge == -R(41, 6)-pi**2
    integral = sp.expand(edge+R(2, 3)*(7*zeta/2)+(pi**4/4+pi**4/6)/4
                         +R(5, 4)*(pi**2/2)-7*zeta/4)
    result = sp.expand(integral-(2-pi**2/6)/3)
    assert sp.expand(3*result/(16*pi**2)-5*pi**2/256-7*zeta/(64*pi**2)
                     +R(23, 384)+45/(32*pi**2)) == 0
    return dict(faces=str(integral), J_minus_mixed=str(result), u="0")


if __name__ == "__main__":
    algebra()
    P, terms = divergence("swap-field.json", F)
    normals(P)
    support = check_faces(P, (FJ, minus, plus))
    transforms()
    result = dict(field_terms=sum(len(p.terms()) for p in P), cleared_terms=terms,
                  face_checks=support, evaluation=summands())
    HERE.joinpath('swap.json').write_text(json.dumps(result, indent=1)+'\n')
    print(result["evaluation"])
