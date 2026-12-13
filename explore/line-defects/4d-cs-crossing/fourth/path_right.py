"""Exact resistance changes and strict bounds for all twelve perpendicular paths."""
from itertools import permutations
import json
from pathlib import Path

import sympy as s
import path as origin

pi = s.pi
adjacent, across = s.symbols("J L", positive=True)
middle = -3*adjacent/(32*pi**2)
outer = 3*(adjacent-across)/(64*pi**2)


def check_resistances():
    if not origin.R:
        origin.check_algebra()
    X, Y, Z, W, U, V, T = lengths = s.symbols("X Y Z W U V T")
    replacements = dict(zip(origin.conductances, [1/t for t in lengths]))
    transform = lambda f: s.cancel(s.prod(lengths)*f.subs(replacements))
    D, G, B = map(transform, (origin.D, origin.G, origin.b1*origin.b2*origin.Delta))
    R = [transform(t) for t in origin.R]
    F = [transform(t) for t in origin.F]
    S = U+W
    total = S+V+T
    p1 = Y*(V*(X+Z+T)+X*T)
    p2 = Z*(T*(X+Y+V)+X*V)
    assert s.expand(B-(X+Y+V)*(X+Z+T)+X**2) == 0
    assert s.expand(G-S*B-p1-p2) == 0
    assert s.expand(D*B-X*Y*Z*G-(B*W+p1)*(B*U+p2)) == 0
    # Complete the square on the two different triangle faces.
    for a, numerator, third, length, gap in (
            (Y+Z+V+T, Y+V, X, V+T, lambda r: V-(V+T)*r),
            (X+Y+V, Y+V, Z+T, V, lambda r: T+(1-r)*V)):
        fraction = numerator/a
        offset = third+a*fraction*(1-fraction)
        assert s.cancel(B-a*offset) == 0
        assert s.cancel((total-length**2/a)*B-a*gap(fraction)**2-G) == 0
    for a, b, l, r_ in ((X, Y, V, 2), (X, Z, T, 1), (Y, Z, V+T, 0)):
        assert s.expand(R[r_]-(a+b+l)*total+l**2) == 0
    items = {}
    for i, j in permutations(range(3), 2):
        r = transform(origin.Rpair[i, j])
        assert s.expand(R[i]*R[j]-r**2-total*G) == 0
        left = s.cancel((-F[i]*R[j]-F[j]*r)/G)
        right = s.cancel((F[j]*R[i]+F[i]*r)/G)
        items[i, j] = (left, right)
    assert items[1, 2] == (-V, -T)
    assert items[1, 0] == (-T-V, T)
    assert items[0, 2] == (V, -T-V)
    # Bound for the integrated split of the B-terminal pair.
    a, b, h, q = s.symbols('a b h q')
    split = s.integrate((q+a)*(h-q+b), (q, 0, h)).subs(b, 1-h-a)
    assert s.expand(split-h**2/2+h**3/3-h*a*(1-h-a)) == 0
    assert s.expand(split-h/4+h**3/12+h*(a-(1-h)/2)**2) == 0
    return {str(pair): list(map(str, terms)) for pair, terms in items.items()}


def check_bounds():
    a, r, x, y = s.symbols('a r x y', positive=True)
    # The middle triangle integral after taking out the fraction a=w/A.
    f = r/s.sqrt(r*(1-r))
    F = (2*r-1)/s.sqrt(r*(1-r))
    assert s.simplify(s.diff(2*f, r)-r/(r*(1-r))**s.Rational(3, 2)) == 0
    assert s.simplify(s.diff(2*F, r)-1/(r*(1-r))**s.Rational(3, 2)) == 0
    assert s.simplify((4*f-4*r*F)-8*s.sqrt(r*(1-r))) == 0
    w = x/(1-a+a*x)
    c = 1-w*a
    assert s.cancel((a*s.diff(w, x))**2*(1-a)/(w*c)
                    - a**2*(1-a)**2/x/(1-a+a*x)**2) == 0
    # Primitive of a(1-a)/(1-a+a*x), evaluated from 0 to 1.
    y0 = 1-a*(1-x)
    antiderivative = (y0**2/2-(1+x)*y0+x*s.log(y0))/(1-x)**3
    assert s.cancel(s.diff(antiderivative, a)-a*(1-a)/y0) == 0
    integral = ((1-x**2)/2+x*s.log(x))/(1-x)**3
    assert s.cancel(antiderivative.subs(a, 1)-antiderivative.subs(a, 0)-integral) == 0
    lower = (1-x)**2/2-(1-x)**3/3
    assert s.cancel(6*lower*integral-(1+2*x)*((1+x)/2+x*s.log(x)/(1-x))) == 0
    core = s.integrate((1+2*x)*(1+x)/(2*s.sqrt(x)), (x, 0, 1))
    L0 = s.expand(s.Rational(8, 9)*(core-3*(pi**2/2-4)+s.Rational(8, 9)))
    assert L0 == s.Rational(5504, 405)-4*pi**2/3
    L1 = s.Rational(8, 9)*pi/2*(pi/8)
    assert L1 == pi**2/18
    area = s.integrate(y*(pi/2-y)*s.sin(2*y), (y, 0, pi/2))
    assert area == s.Rational(1, 2)
    tail = s.integrate((1-r)*2*s.sqrt(r), (r, 0, s.Rational(1, 4)))
    tail += s.integrate(1-r, (r, s.Rational(1, 4), 1))
    J1 = s.expand(s.Rational(2, 9)*(4*area-tail))
    assert J1 == s.Rational(757, 2160)
    J0 = (s.Rational(2, 3)*s.integrate(a**s.Rational(3, 2)*(1-a), (a, 0, 1))
          * s.integrate(lower/s.sqrt(x), (x, 0, 1)))
    assert J0 == s.Rational(64, 3675)
    assert 0 < J0 < J1 < L0.subs(pi, s.Rational(22, 7))
    return dict(adjacent=[str(J0), str(J1)], across=[str(L0), str(L1)],
                middle=str(middle), outer=str(outer))


if __name__ == '__main__':
    record = dict(rationalized=check_resistances(), bounds=check_bounds())
    Path(__file__).with_suffix('.json').write_text(json.dumps(record, indent=1)+'\n')
    print(record)
