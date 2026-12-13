"""Four-CWY-vertex ring. Ordered chambers and full Gaussian and moment checks."""
from itertools import permutations
import json
from pathlib import Path
import sys
from functools import cache

import sympy as S

from four_census import RING, RING_PAIRS
from four_colors import color

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/'individual-bulk'))
from verify_remaining_topologies import multiply, propagator_numerator

pi = S.pi


def tails(k, U, W, V):
    """The two rung sums at k=m+1, with parity-zeta tails of orders 2,3,4."""
    return (32*(U**2+V)+56*U-(32*U+28)/k-(48*U+20)/k**2,
            -16*(U**2+V)-28*U+(16*U+14)/k+(32*U+12)/k**2-8*W)


@cache
def coefficient(m):
    """Coefficients after extracting sin(theta)/z^4, ordered as RING_PAIRS."""
    if not isinstance(m, int) or m < 0:
        raise ValueError(m)
    k = S.Integer(m+1)
    base = 1+(m % 2)
    zetas = [pi**2/6, S.zeta(3), pi**4/90]
    U, W, V = [(1-S.Rational(1, 2**n) if base == 1 else S.Rational(1, 2**n))*z
               -sum(S.Rational(1, i**n) for i in range(base, m+1, 2))
               for n, z in enumerate(zetas, 2)]
    A, B = tails(k, U, W, V)
    F = (1 if not m % 2 else 2/pi)*S.prod(S.Rational(i-1, i) for i in range(base+1, m+1, 2))
    factor = -3/(128*pi**2)*k**2*F
    return tuple(S.expand(factor*t) for t in ((-A, A, 0) if m % 2 else (A, A, B)))


def perpendicular():
    return coefficient(0)


def colored(m):
    colors = [color(*pair, RING) for pair in RING_PAIRS]
    return tuple(S.expand(sum(a*b for a, b in zip(coefficient(m), channel)))
                 for channel in zip(*colors))


def sign(p):
    return (-1)**sum(p[j] < p[i] for j in range(len(p)) for i in range(j))


def check_exterior():
    E = [(i, (i+1) % 4) for i in range(4)]
    points = [(0, 0, 0)]+[S.symbols(f'p{i} q{i} b{i}') for i in range(1, 4)]
    rel = multiply([{k: v for k, v in propagator_numerator(points, e).items() if not k & 7}
                    for e in E])
    det = S.Matrix([[1, *p] for p in points]).det()
    assert len(rel) == 9
    for j in range(9):
        r, c = divmod(j, 3)
        h = points[r+1][c]*(1+(c == 2))
        assert S.expand(rel[4088 ^ (1 << (j+3))]+2*(-1)**j*det*h) == 0
    # Restrict attachments to the three translations and weighted Euler vector.
    p, q, b = (S.symbols(t+'0:4') for t in ('p', 'q', 'b'))
    for n in range(5):
        W = S.Matrix([[2*b[i], 0, -p[i], 0] if i < n
                      else [0, 2*(b[i]-1), -q[i], -2*q[i]] for i in range(4)])
        expected = 8*(b[1]*p[0]-b[0]*p[1])*((1-b[3])*q[2]-(1-b[2])*q[3])
        assert S.expand(W.det()-(expected if n == 2 else 0)) == 0
    slots = [slot for i, j in E for slot in (3*i+2, 3*j+1)]+[3*i for i in range(4)]
    assert sign(slots)*(-1)**4 == -1
    # Mixed components alone reproduce the oriented matrix-propagator contraction.
    points = [(1, 2, 3), (2, 3, 5), (3, 7, 11), (13, 17, 19)]
    def one_form(i, h):
        a, b, c = points[i]
        return [2*c, 0, -a] if h == 0 else [0, 2*(c-1), -b]
    def form(i, h):
        return {1 << (3*i+j): u for j, u in enumerate(one_form(i, h)) if u}
    def skew(x, y, z):
        return S.Matrix([[0, z, -y], [-z, 0, x], [y, -x, 0]])
    def gauge(i, j):
        x, y, z = (a-b for a, b in zip(points[i], points[j]))
        return skew(x, y, 2*z)
    sector = []
    for first, second in RING_PAIRS:
        i, j = first
        k, l = second
        arms = [form(v, v in second) for v in range(4)]
        parts = []
        for degree in (None, (1, 1), (0, 2), (2, 0)):
            full = [propagator_numerator(points, e, degree) for e in E]+arms
            parts.append(multiply(full).get(4095, 0))
        raw, mixed, left, right = parts
        assert raw == mixed+left+right and all(parts)
        direct = S.eye(3)
        for v, w in E:
            direct = direct*skew(*one_form(v, v in second))*gauge(v, w)
        assert direct.trace() == -mixed
        det = S.Matrix([[1, *points[v]] for v in first+second]).det()
        LA = points[j][2]*points[i][0]-points[i][2]*points[j][0]
        LB = (1-points[l][2])*points[k][1]-(1-points[k][2])*points[l][1]
        assert -raw == 16*det*LA*LB
        sector.append(list(map(int, parts)))
    # Same convention on the two-vertex tree in ../cubic-trace.md, z_A-z_B=-1.
    W = multiply([propagator_numerator(points, (0, 1))]+[form(i, a) for i in range(2)
                                                          for a in range(2)])[63]
    F = [(points[0][2]-a)*(points[0][a]-points[1][a])
         -(points[0][2]-points[1][2])*points[0][a] for a in range(2)]
    assert -W == 8*F[0]*F[1] and W != 0
    return sector


def check_gaussian():
    """Direct quartic Wick expectation, all 24 placements, rational heat samples."""
    C = S.symbols('c')
    e = [S.eye(4)[:, i] for i in range(4)]
    tested = 0
    for t, ell in [([2, 3, 7, 11], [3, 5, 7, 13]), ([5, 4, 2, 9], [2, 4, 6, 8])]:
        t = [S.Rational(x, sum(t)) for x in t]
        D = S.diag(*(S.Rational(1, l) for l in ell))
        M = D.copy()
        for i in range(4):
            u = e[i]-e[(i+1) % 4]
            M += u*u.T/t[i]
        cov = M.inv()/2
        H = M.inv()*D
        K = D-D*H
        T = M.det()
        for i, j, k, l in permutations(range(4)):
            A, B = [i, j], [k, l]
            h = H*(e[k]+e[l])
            z = S.ones(4, 1)-h
            g = (D*h)[i]+(D*h)[j]
            a, b, f = (K.extract(A, A).det()/g, K.extract(B, B).det()/g,
                       K.extract(A, B).det()/g)
            LA, LB = h[j]*e[i]-h[i]*e[j], z[l]*e[k]-z[k]*e[l]
            A0 = g/(2*D[i, i]*D[j, j])
            B0 = g/(2*D[k, k]*D[l, l])
            assert H.det()*A0*B0 == g**2/(4*T)
            u, v = D.inv()*LA/(2*A0), D.inv()*LB/(2*B0)
            assert (u.T*K*u)[0] == a and (v.T*K*v)[0] == b and (u.T*K*v)[0] == -f
            assert (u.T*K*(e[k]+e[l]))[0] == (v.T*K*(e[i]+e[j]))[0] == 0
            R = S.Matrix([[a, -f], [-f, b]]).inv()
            arc = lambda i, j: {(i+r) % 4 for r in range((j-i) % 4)}
            length = lambda s: sum(t[m] for m in s)
            x, y = length(arc(i, j)), length(arc(k, l))
            assert R[0, 0] == x*(1-x)+ell[i]+ell[j]
            assert R[1, 1] == y*(1-y)+ell[k]+ell[l]
            assert R[0, 1] == length(arc(i, j) & arc(k, l))-x*y
            assert T*g*S.prod(ell)*S.prod(t) == R.det()
            # Directly expand det[1,p,q,h], avoiding the H^{-1} change.
            X, Y = S.Integer(7), S.Integer(-4)
            means = [H*(Y*e[k]+2*(e[k]+e[l])), H*(X*e[i]-3*(e[i]+e[j]))]
            def moment(fs):
                if not fs:
                    return 1
                d, w = fs[0]
                total = (w.T*means[d])[0]*moment(fs[1:])
                for n, (a_, z_) in enumerate(fs[1:], 1):
                    total += (C if d != a_ else 1)*(w.T*cov*z_)[0]*moment(fs[1:n]+fs[n+1:])
                return total
            expectation = 0
            for r, s in permutations([i, j, k, l], 2):
                rest = [q for q in (i, j, k, l) if q not in (r, s)]
                weight = sign((r, s, *rest))*sign((i, j, k, l))*(h[rest[1]]-h[rest[0]])
                expectation += weight*moment([(0, e[r]), (1, e[s]), (0, LA), (1, LB)])
            bracket = 1-C*C-6*C*f*X*Y-4*f*f*X*X*Y*Y
            assert S.expand(expectation+g**2/(4*T)*bracket) == 0
            tested += 1
    return tested


def check_moments():
    x, r, c, u = S.symbols('x r c u', positive=True)
    F = 1/S.sqrt(1-x**2)
    for fn in (F, 2*S.asin(x)*F/pi):
        assert S.simplify((1-x*x)*fn.diff(x, 2)-3*x*fn.diff(x)-fn) == 0
    # Rational primitive from the odds ratio t=r^2.
    t = S.symbols('t', positive=True)
    antiderivative = ((t+1)*S.log((x+1)/(x+t))/(t-1)**3
                      + (1/(x+1)+t/(x+t))/(t-1)**2)
    assert S.cancel(antiderivative.diff(x)-x/(1+x)**2/(x+t)**2) == 0
    density = -2*(1-r**2)*antiderivative.subs({x: 0, t: r*r})
    J = r*S.log(1/r)/(1-r**2)
    assert S.simplify(density-4*J.diff(r)) == 0
    assert S.limit(J, r, 1) == S.Rational(1, 2) and S.limit(J, r, 0) == 0
    k, U, W, V = S.symbols('k U W V')
    shift = lambda f: f.subs({k: k+2, U: U-k**(-2), W: W-k**(-3),
                              V: V-k**(-4)}, simultaneous=True)
    A, B = 2-4*(k-1)*U, 4*k*U-2-2/k
    G = (k-2)**2*U-(k-1)/2+1
    assert S.cancel(G-shift(G)-A) == S.cancel(4*shift(G)/k-B) == 0
    for F, R in zip((A, B), tails(k, U, W, V)):
        assert S.cancel(R-shift(R)-16*F/k**2/(k+2)**2) == 0
    # Closed perpendicular values, including the two separate adjacent chambers.
    A0 = 5*pi**4/6-3*pi**2-48
    B0 = -5*pi**4/12-7*S.zeta(3)+5*pi**2/2+26
    for x, y in zip(perpendicular(), (A0, A0, B0)):
        assert S.expand(x+3*y/(128*pi**2)) == 0
    for m in range(10):
        a, b, c = coefficient(m)
        assert a == (-1)**m*b and (c == 0) == bool(m % 2)


if __name__ == '__main__':
    sectors = check_exterior()
    checked = check_gaussian()
    check_moments()
    result = dict(raw_exterior_total_mixed_left_right=sectors, gaussian_controls=checked,
                  perpendicular=list(map(str, perpendicular())),
                  perpendicular_colored_P_I=list(map(str, colored(0))),
                  series_after_sine=[list(map(str, coefficient(m))) for m in range(6)])
    HERE.joinpath('ring.json').write_text(json.dumps(result, indent=1)+'\n')
    print(result['perpendicular'], checked, 'Gaussian controls passed')
