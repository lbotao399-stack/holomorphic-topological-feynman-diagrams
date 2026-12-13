"""All 57 ordinary fourth-order chambers and the identical-line quantum insertion."""
from functools import cache
from itertools import combinations
import json
from pathlib import Path

import sympy as s

from four_census import ordered, RING_PAIRS
from four_colors import color, N
import exchanges
import path_right
import ring
import series

pi = s.pi
R = s.Rational
A, B, C, D, a, b, c, d = s.symbols("A B C D a b c d")
H, G, h, g, U, V, W = s.symbols("H G h g U V W")
x = s.symbols("x")  # theta / pi
J, L = path_right.adjacent, path_right.across
graphs = tuple(ordered())


def sector(name):
    if name in ("paired", "exchange"):
        return name
    return "path" if name.startswith("path") else "ring"


@cache
def tensor(first, second, vertices):
    return s.Matrix(color(first, second, vertices))


def ward(x):
    gamma = N**2/144+N**2/(48*pi**2)+R(1, 24)
    return 8*gamma*s.Matrix([N*x/2-1/N, (1+N**-2-x)/2])


def direct_value(second):
    return exchanges.perpendicular(second).subs({exchanges.g: pi**-2,
                                                 exchanges.h: s.zeta(3)/pi**2})


def formal(name, first, second):
    """Exact symmetry reduction, with independent symbols at the reflected angle."""
    if name == "exchange":
        return s.Symbol("E"+"".join(map(str, second)))
    if name == "paired":
        i, j = first.index(5), second.index(5)
        if second.index(2) < second.index(3):
            return -s.Matrix([[A, B, C], [B, D, B], [C, B, A]])[i, j]
        return s.Matrix([[a, b, c], [b, d, b], [c, b, a]])[i, 2-j]
    if name.startswith("path"):
        long, short = (first, second) if name == "path-A" else (second, first)
        pair = (H, G) if short == (3, 4) else (h, g)
        return pair[long.index(1) != 1]
    return (U, V, W)[RING_PAIRS.index((first, second))]


def term(name, first, second, angle, angular=0, depth=0):
    """One angular contribution (tree terms at a fixed inner projective depth).

    Direct exchanges use the difference of two consecutive positive rectangles.
    For trees sum depth before angular. The ring coefficient has no inner sum.
    Angle in radians, 0 < angle < pi.
    """
    cosine, sine = s.cos(angle), s.sin(angle)
    if name == "exchange":
        def cut(n):
            if n < 0:
                return 0
            values = exchanges.chamber(second, n, cosine == 0)
            return sum(R(v.numerator, v.denominator)*cosine**j*pi**k
                       for (j, k), v in values.items())
        return sine**12/pi**4*(cut(angular)-cut(angular-1))
    if name == "paired":
        i, j = [(0, 1, 5).index(k) for k in (first[0], first[-1])]
        r, t = [(2, 3, 5).index(k) for k in (second[0], second[-1])]
        return sum(series.paired_value(i, j, r, t, l, m, angular-l-m, cosine, depth)
                   for l in range(angular+1) for m in range(angular+1-l))
    if name.startswith("path"):
        long, short = (first, second) if name == "path-A" else (second, first)
        i, j = [(1, 0, 2)[k] for k in (long[0], long[-1])]
        tau = 1 if short == (3, 4) else -1
        return sum(series.path_value(i, j, tau, m, angular-m, cosine, depth)
                   for m in range(angular+1))
    return sine*cosine**angular*ring.coefficient(angular)[RING_PAIRS.index((first, second))]


def collect(value):
    out = {k: s.zeros(2, 1) for k in ("exchange", "paired", "path", "ring")}
    for name, first, second, vertices in graphs:
        out[sector(name)] += tensor(first, second, vertices)*value(name, first, second)
    return {k: v.applyfunc(s.expand) for k, v in out.items()}


def angular_piece(label, angle, angular=0, depth=0):
    """Return the (P,I) column in one of the four ordinary sectors."""
    if label not in ("exchange", "paired", "path", "ring"):
        raise ValueError(label)
    if label in ("exchange", "ring") and depth != 0:
        return s.zeros(2, 1)
    return sum((tensor(f, y, v)*term(n, f, y, angle, angular, depth)
                for n, f, y, v in graphs if sector(n) == label),
               s.zeros(2, 1)).applyfunc(s.expand)


@cache
def fusion():
    """Comparison series, determined separately through x_spectral^4."""
    t = s.Symbol("t")
    log_coefs = [-1/N, R(1, 2), -(N**2+1)/(6*N), R(1, 4)]
    # Difference equation for the unshifted logarithm, through degree five.
    def primitive(y):
        return sum(c0*y**m for m, c0 in enumerate(log_coefs, 1))
    for j in range(2, 6):
        lhs = sum(log_coefs[m-1]*s.binomial(-m, j-m)*N**(j-m)
                  for m in range(1, min(j, 5)))
        rhs = sum(s.binomial(-2*m, j-2*m)*N**(j-2*m)/m for m in range(1, j//2+1))
        assert s.expand(lhs-rhs) == 0
    log_poly = primitive(t)
    exp_poly = sum(log_poly**i/s.factorial(i) for i in range(5))
    def shift(expr):
        return s.expand(sum(s.expand(expr).coeff(t, m)*s.binomial(3, m-1)
                            *(N*x/2)**(4-m) for m in range(1, 5)))
    return s.Matrix([shift(t*exp_poly), shift(exp_poly)])


def check_formal():
    f = collect(formal)
    # Each direct diagram individually has these four lower Laurent coefficients.
    for order in exchanges.orders:
        inv = sum(order[i] > order[j] for i, j in combinations(range(4), 2))
        even = sum(sum(a > b for a, b in combinations(w, 2)) % 2 == 0
                   for w in combinations(order, 3))
        p, i = exchanges.exchange(order)
        assert p.coeff(N, -3) == -4 and i.coeff(N, -4) == 1
        assert p.coeff(N, -1) == inv-even and i.coeff(N, -2) == 6-inv
    for name, first, second, vertices in graphs:
        p, i = tensor(first, second, vertices)
        assert (p+i).subs(N, 1) == 0
        if name == "paired":
            assert p.coeff(N, -1) == -2 and i.coeff(N, -2) == 0
    tree = s.Symbol("unrestricted")
    odd = 6*tree-1+3*x
    neg = s.Matrix([(x/4-(1-odd)/6-tree)/N-1/(6*N**3),
                    (1-x)/(4*N**2)+1/(24*N**4)])
    expected = fusion()
    ordinary = sum(f.values(), s.zeros(2, 1))
    for i in range(2):
        assert s.expand(sum((expected[i]-ward(x)[i]).expand().coeff(N, m)*N**m
                            for m in range(-4, 0))-neg[i]) == 0
        assert s.expand(ordinary[i]*N**4).as_poly(N).degree() <= 7-i
    assert s.expand(sum(expected).subs(N, 1)) == s.expand(sum(ward(x)).subs(N, 1)) == 0
    # Reversing all second-line attachments at rank two, before graph relabeling.
    cross = s.Matrix([[-1, 0], [1, 1]])
    for name, first, second, vertices in graphs:
        left = tensor(first, second, vertices).subs(N, 2)
        right = (-1)**len(second)*tensor(first, second[::-1], vertices).subs(N, 2)
        assert left == cross*right
    for F in (ward(x), expected):
        assert (F.subs(N, 2)-cross*F.subs({N: 2, x: 1-x})).applyfunc(s.expand) == s.zeros(2, 1)
    # Check the form and reflection parity on the full rank polynomial.
    u, z, r = s.symbols("u z r")
    difference = s.Matrix([N*((N**2-4)*u+z), (N**2-1)*r-((N**2-4)*u+z)])
    assert difference.subs(N, 2) == cross*difference.subs({N: 2, z: -z})
    assert s.expand(sum(difference).subs(N, 1)) == 0
    assert s.expand(N*difference[0]+N**2*difference[1]-N**2*(N**2-1)*r) == 0
    return f


def check_perpendicular(f):
    subs = {a: A, b: B, c: C, d: D, H: path_right.middle, G: path_right.outer,
            h: path_right.middle, g: path_right.outer,
            **dict(zip((U, V, W), ring.perpendicular()))}
    subs.update({formal(n, first, second): direct_value(second)
                 for n, first, second, _ in graphs if n == "exchange"})
    sectors = {k: v.subs(subs).applyfunc(s.expand) for k, v in f.items()}
    sectors["ward"] = ward(R(1, 2)).applyfunc(s.expand)
    complete = sum(sectors.values(), s.zeros(2, 1))
    delta = (complete-fusion().subs(x, R(1, 2))).applyfunc(s.expand)
    u = delta[0].coeff(N, 3)
    v = delta[1].coeff(N, 2)
    assert s.expand(delta[0]-N*(N**2-4)*u) == 0
    assert s.expand(delta[1]-3*u-(N**2-1)*v) == 0
    assert s.expand(u-(-2*A+3*J/(16*pi**2)-5*pi**2/256-7*s.zeta(3)/(64*pi**2)
                       +R(23, 384)+45/(32*pi**2))) == 0
    assert s.expand(v-(4*B-2*C-D+9*J/(16*pi**2)-3*L/(8*pi**2)-15*pi**2/128
                       +7*s.zeta(3)/(16*pi**2)+R(1, 3)+61/(8*pi**2))) == 0
    assert s.expand(complete[0].subs(N, 2)) == 0
    return sectors, u, v


def leading():
    """Test all scalar map entries against the symmetry-reduced matrix."""
    angle = s.acos(R(3, 5))
    reduced = {}
    totals = {k: s.zeros(2, 1) for k in ("exchange", "paired", "path", "ring")}
    for name, first, second, vertices in graphs:
        raw = term(name, first, second, angle)
        symbol = formal(name, first, second)
        sign, key = symbol.as_coeff_Mul()
        val = s.expand(raw/sign)
        if key in reduced:
            assert s.expand(reduced[key]-val) == 0
        reduced[key] = val
        totals[sector(name)] += raw*tensor(first, second, vertices)
    for key, val in collect(formal).items():
        assert (val.subs(reduced)-totals[key]).applyfunc(s.expand) == s.zeros(2, 1)
    return {k: list(map(str, v.applyfunc(s.expand))) for k, v in totals.items()}


if __name__ == "__main__":
    f = check_formal()
    perpendicular, u, v = check_perpendicular(f)
    record = dict(ordinary_chambers=len(graphs), rank_two_reversals=len(graphs),
                  convention=["P", "I"], correction=list(map(str, ward(x))),
                  sectors={k: list(map(str, v)) for k, v in f.items()},
                  perpendicular={k: list(map(str, v)) for k, v in perpendicular.items()},
                  comparison=list(map(str, fusion())),
                  perpendicular_residual=dict(u=str(u), v=str(v)),
                  leading_shell_cosine_three_fifths=leading())
    Path(__file__).with_suffix('.json').write_text(json.dumps(record, indent=1)+'\n')
    print('57 ordered diagrams, leading angular and projective terms, matrix reduction passed')
