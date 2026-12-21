"""Six independent magnetic fluxes on a product of four surfaces in M-theory."""
import sys
from collections import Counter
from math import prod

import sympy as s

from flux import calculate
from source import action
from surfaces import CURVATURES, EXTERNAL, FLUXES, PAIRS, classes, contraction

u, v, w, x, y, z = FLUXES
q = sum(t**2 for t in FLUXES)
wedge = u*z + v*y + w*x
incident = [sum(t**2 for t, pair in zip(FLUXES, PAIRS) if i in pair) for i in range(4)]
shell = {EXTERNAL: -q/12, **dict(zip(CURVATURES, [t/2-q/6 for t in incident]))}


def section(word, predicted):
    """Compare the two independent polynomial contractions BEFORE weighting."""
    actual = Counter()
    for term, coefficient in contraction(word, dim=3).items():
        # coordinate pairs (01),(23),(45),(67), where the entries are binary
        # direction labels. The complementary unions have normals 4,2,6.
        normals = [(4, 2, 6, 6, 2, 4)[index-4] for index in term]
        actual[tuple(normals.count(i) for i in range(1, 8))] += coefficient
    reference = Counter({p: value for p, value in predicted.items()
                         if p[0] == p[2] == p[4] == p[6] == 0})
    assert reference == actual


def five_dimensions(data):
    """Recover (E.2) at zero Weyl curvature, including its mixed terms."""
    total = sum(classes(data, dim=5).values()).as_expr()
    flux = (u, v, x)
    norm = sum(a**2 for a in flux)
    p = u**2*v**2 + u**2*x**2 + v**2*x**2
    r = prod(flux)**2
    rule = {w: 0, y: 0, z: 0, EXTERNAL: -norm/24, CURVATURES[3]: 0}
    rule.update(zip(CURVATURES[:3], (norm/3-a**2/2 for a in (x, v, u))))
    expected = 1423*norm**4/36 - 499*norm**2*p/3 + 108*p**2 + 180*norm*r
    assert (total.xreplace(rule) - expected).expand() == 0
    print("AdS5, three surfaces, (E.2) at W=0: all 15 even monomials")


def magnetic(operators):
    for name, polynomial in operators.items():
        print(name, len(polynomial.terms()))
    full = sum(operators.values()).as_expr()
    value = full.xreplace(shell).expand()
    a = [u+z, v+y, w+x]
    b = [u-z, v-y, w-x]
    plus = sum(i**4 for i in a)
    minus = sum(j**4 for j in b)
    mixed = sum(i**2*j**2 for i, j in zip(a, b))
    invariant = (34*q**4/9 - q**2*(17*(plus+minus)/3 + 9*mixed)
                 - q*sum(i**6+j**6 - 16*i**2*j**2*(i**2+j**2) for i, j in zip(a, b))
                 + 9*(plus**2+minus**2)/16 + 63*plus*minus/8
                 + 9*mixed*(plus+minus)/2 + 9*mixed**2 - 90*q*prod(a+b))
    residual = s.Poly(value-invariant, *FLUXES)
    quotient = residual.exquo(s.Poly(wedge, *FLUXES))
    assert quotient.total_degree() == 6
    print("six-flux identity modulo G wedge G; quotient terms", len(quotient.terms()))
    first = {x: 0, y: 0, z: 0}
    t = u**2+v**2+w**2
    p = u**2*v**2+v**2*w**2+w**2*u**2
    assert (value.xreplace(first) - 4*(t**2 - 3*p)*(91*t**2-81*p)/9).expand() == 0
    print("one common surface: 4(q^2-3p)(91q^2-81p)/9")
    equal = {z: u, y: v, x: -w}
    assert wedge.xreplace(equal) == u**2+v**2-w**2
    relation = s.Poly(w**2-u**2-v**2, w, u, v)
    target = -64*(20*w**8 + 132*u**2*v**2*w**4 - 81*u**4*v**4)/9
    assert s.Poly(value.xreplace(equal)-target, w, u, v).rem(relation).is_zero
    print("equal radii: -64(20 w^8 + 132 u^2 v^2 w^4 - 81 u^4 v^4)/9")
    endpoint = {u: 0, v: 1, w: 1}
    contributions = [op.as_expr().xreplace(shell).xreplace(equal).xreplace(endpoint)
                     for op in operators.values()]
    assert sum(contributions) == -s.Rational(1280, 9)
    print("endpoint by class", contributions, "sum", sum(contributions))
    return full


def radii(full):
    """Dimensionless trial radii, fixed periods. Logarithmic derivatives at one."""
    h, r = s.symbols("h r", positive=True)
    # L=1, hence w^2=3.
    a, b = s.symbols("a b")
    trial = {EXTERNAL: -1/h**2, **dict.fromkeys(CURVATURES, 1/r**2)}
    trial.update(zip(FLUXES, [i/r**4 for i in (a, b, s.sqrt(3), -s.sqrt(3), b, a)]))
    lead = h**3*r**8*(-6/h**2 + 8/r**2 - 6/r**8)
    correction = s.expand(full.xreplace(trial)*h**3*r**8)
    origin = {h: 1, r: 1}
    grad = s.Matrix([s.diff(lead, i) for i in (h, r)])
    assert grad.subs(origin) == s.zeros(2, 1)
    hessian = grad.jacobian((h, r)).subs(origin)
    assert hessian == s.Matrix([[12, 96], [96, -96]])
    print("two common radii, leading Hessian determinant", hessian.det())
    def ring(p):
        return s.rem(p.expand(), a**2+b**2-3, a).factor()
    shift = -hessian.inv()*s.Matrix([correction.diff(t).subs(origin) for t in (h, r)])
    shift = shift.applyfunc(ring)
    print("fixed-period radius shifts in pi^2 lp^6/(18432 L^6)", list(shift))
    # Compare the critical value with the direct derivative in the external curvature.
    c = -correction.subs(origin)/4
    wald = 8*shift[1] + shift[0] + full.diff(EXTERNAL).xreplace(trial).subs(origin)/6
    assert ring(c-wald) == 0
    print("Wald and critical value coincide")
    # Independently varying all four radii must reduce to the common derivative.
    for i in range(1, 4):
        def log_scale(j):
            terms = [2*CURVATURES[j]*full.diff(CURVATURES[j])]
            terms.extend(2*t*full.diff(t) for t, pair in zip(FLUXES, PAIRS) if j in pair)
            return sum(terms).xreplace(trial).subs(origin)
        assert ring(log_scale(i)-log_scale(0)) == 0
    print("three relative radius sources vanish")


def masses():
    d = s.Symbol("d")
    flux2 = [3*d, 3*(1-d), 3, 3, 3*(1-d), 3*d]
    # y_i = exp(-2 u_i) in the three-dimensional Einstein frame.
    coords = s.symbols("y1:5")
    potential = prod(coords)**2*(-2*sum(coords) + sum(
        f*(coords[i]*coords[j])**2/2 for (i, j), f in zip(PAIRS, flux2)))
    unit = dict.fromkeys(coords, 1)
    grad = s.Matrix([potential.diff(y) for y in coords])
    assert potential.subs(unit) == -2
    assert grad.subs(unit) == s.zeros(4, 1)
    kinetic = 4*s.eye(4)+8*s.ones(4)
    hessian = 4*grad.jacobian(coords).subs(unit)
    vectors = s.Matrix([[1, 1, 1, 1], [1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]])
    spectrum = [6, 12*d-2, 10-12*d, 10]
    assert (hessian*vectors - kinetic*vectors*s.diag(*spectrum)).expand() == s.zeros(4)
    print("homogeneous masses times L^2", spectrum)
    for i, j, n in [(16, 63, 65), (25, 60, 65), (33, 56, 65), (39, 52, 65)]:
        assert i**2+j**2 == n**2
        ratio = s.Rational(i**2, n**2)
        product = ratio*(1-ratio)
        lightest = min(s.sympify(m).subs(d, ratio) for m in spectrum)
        delta = 3*(20+132*product-81*product**2)/32
        print("periods", (i, j, n), "smallest mass", lightest,
              "relative central shift times n^2", delta)


def main(data):
    calculate(data, section)
    print("independent contractions on three complementary pairs: 147/147")
    operators = classes(data)
    assert sum(len(data[name]) for name in operators) == 522
    five_dimensions(data)
    full = magnetic(operators)
    radii(full)
    masses()


if __name__ == "__main__":
    with action(*sys.argv[1:]) as data:
        main(data)
