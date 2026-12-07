"""Exact six-chamber cubic exchange integrals at a perpendicular crossing.

The analytic replay uses a correlation marginal.  A separate positive arcsine
series, with an explicit rational tail, checks the original Gaussian-mixture
integral.  Integer trace-dual matrix contractions check all six color words.
"""

from fractions import Fraction
from itertools import permutations, product
from math import comb, isqrt

import numpy as np
import sympy as sp


def zero(expression):
    if sp.factor(expression) != 0:
        raise ArithmeticError(expression)


def correlation_measure():
    u, v, rho = sp.symbols("u v rho", positive=True)
    # Exponential mixing shares: t1/t2=u/(1-u), t3/t2=v/(1-v).
    a, b = u / (1 - u), v / (1 - v)
    transformed = 2 / (1 + a + b) ** 3 / ((1 - u) ** 2 * (1 - v) ** 2)
    zero(transformed - 2 * (1 - u) * (1 - v) / (1 - u * v) ** 3)

    integrand = (1 - u) * (1 - rho**2 / u) / u
    primitive = (1 + rho**2) * sp.log(u) - u + rho**2 / u
    zero(sp.diff(primitive, u) - integrand)
    difference = sp.expand(primitive.subs(u, 1) - primitive.subs(u, rho**2))
    zero(difference + (1 + rho**2) * sp.log(rho**2) + 2 * (1 - rho**2))
    density = 4 * rho / (1 - rho**2) ** 3 * difference
    cumulative = 2 - 2 / (1 - rho**2) - 2 * rho**2 * sp.log(rho**2) / (1 - rho**2) ** 2
    zero(sp.diff(cumulative, rho) - density)
    zero(sp.limit(cumulative, rho, 0))
    zero(sp.limit(cumulative, rho, 1) - 1)
    print("Original exponential-mixture Jacobian, correlation marginal and normalized endpoints passed.")


def angular_integral():
    phi = sp.symbols("phi", positive=True)
    distribution = ((1 + sp.cos(phi)**2) / sp.sin(phi)**2
                    + 4 * sp.cos(phi)**2 * sp.log(sp.cos(phi)) / sp.sin(phi)**4)
    primitive = phi / 3 - 2 * sp.cot(phi) / 3 - 4 * sp.cot(phi)**3 * sp.log(sp.cos(phi)) / 3
    zero(sp.trigsimp(sp.diff(primitive, phi) - distribution))
    zero(sp.limit(primitive, phi, 0, dir="+"))
    zero(sp.limit(primitive, phi, sp.pi / 2, dir="-") - sp.pi / 6)
    # The only remaining logarithmic integral has endpoint contribution -1.
    x = sp.symbols("x", positive=True)
    rational_log = 1 / (1 - x) + x * sp.log(x) / (1 - x)**2
    boundary = sp.log(x) / (1 - x) - sp.log(x)
    zero(sp.diff(boundary, x) - sp.log(x) / (1 - x) - rational_log)
    zero(sp.limit(boundary, x, 0, dir="+"))
    zero(sp.limit(boundary, x, 1, dir="-") + 1)
    logarithmic_integral = sp.zeta(2) - 1
    angle_second_moment = sp.pi**2 / 6 - sp.Rational(2, 3) * logarithmic_integral
    zero(angle_second_moment - (sp.pi**2 / 18 + sp.Rational(2, 3)))
    probability = 3 * angle_second_moment / (2 * sp.pi**2)
    zero(probability - sp.Rational(1, 12) - 1 / sp.pi**2)
    print("Angular antiderivative, both endpoint limits and complete logarithmic integral passed.")


def atan_interval(denominator, terms):
    partial = sum((Fraction((-1)**j, (2*j+1) * denominator**(2*j+1))
                   for j in range(terms)), Fraction())
    following = partial + Fraction((-1)**terms, (2*terms+1) * denominator**(2*terms+1))
    return min(partial, following), max(partial, following)


def independent_positive_series(terms=256):
    # Independent original two-share integral of rho^(2n): expand
    # 2(1-u)(1-v)/(1-uv)^3 and perform two beta integrals.
    n, j = sp.symbols("n j", integer=True, positive=True)
    summand = (j-n)*(j-n+1) / (j*j*(j+1)**2)
    telescoper = (n*(n+1)/(j+1)**2 + n*(n-1)/j**2
                  + (2*n*n-1)/(j+1) - (2*n*n-1)/j)
    zero(summand - telescoper)
    zero(n*(n+1)/(n+1)**2 + (2*n*n-1)/(n+1) - (2*n-1))
    # arcsin(rho)^2 = 1/2 sum 4^n rho^(2n)/(n^2 binomial(2n,n)).
    x = sp.symbols("x")
    zero(sp.simplify((1-x*x)*sp.diff(sp.asin(x)**2, x, 2)
                     - x*sp.diff(sp.asin(x)**2, x)-2))
    zero((sp.asin(x)**2).subs(x, 0))
    zero(sp.diff(sp.asin(x)**2, x).subs(x, 0))
    coefficient_n = 4**n*sp.factorial(n)**2/(2*n*n*sp.factorial(2*n))
    zero(coefficient_n.subs(n, 1)-1)
    zero(sp.simplify((2*n+2)*(2*n+1)*coefficient_n.subs(n, n+1)
                     - 4*n*n*coefficient_n))
    for order in range(1, 10):
        coefficient = sp.expand(sp.series(sp.asin(x)**2, x, 0, 20).removeO()).coeff(x, 2*order)
        zero(coefficient - sp.Rational(4**order, 2*order*order*comb(2*order, order)))

    # A fully rational enclosure of pi, using Machin's identity and the
    # alternating arctangent remainder; no floating-point values are used.
    tangent = Fraction(1, 5)
    tangent_four = 4*tangent*(1-tangent*tangent)/(1-6*tangent*tangent+tangent**4)
    if (tangent_four-Fraction(1, 239))/(1+tangent_four/Fraction(239)) != 1:
        raise ArithmeticError("Machin tangent identity failed")
    lo5, hi5 = atan_interval(5, 24)
    lo239, hi239 = atan_interval(239, 8)
    pi_lo, pi_hi = 16*lo5 - 4*hi239, 16*hi5 - 4*lo239
    if not (3 < pi_lo < pi_hi < 4):
        raise ArithmeticError("Invalid Machin enclosure")
    pi2_lo, pi2_hi = pi_lo*pi_lo, pi_hi*pi_hi
    zeta2_lo, zeta2_hi = pi2_lo/6, pi2_hi/6

    lower = upper = Fraction()
    harmonic2 = Fraction()
    for order in range(1, terms+1):
        harmonic2 += Fraction(1, order*order)
        multiplier = Fraction(4**order, 2*order*order*comb(2*order, order))
        moment_lo = 2*order*order*(zeta2_lo-harmonic2)-2*order+1
        moment_hi = 2*order*order*(zeta2_hi-harmonic2)-2*order+1
        if not (0 < moment_lo <= moment_hi <= Fraction(1, 3*order)):
            raise ArithmeticError((order, "moment bound"))
        lower += multiplier * moment_lo
        upper += multiplier * moment_hi

    # Coefficientwise positivity proves M_n <= 1/(3n):
    # exp(t)(1-t/2+t^2/12) - (1+t/2+t^2/12)
    # has coefficient (j-3)(j-4)/(12*j!) at every j >= 5.
    for order in range(5, 20):
        if (order-3)*(order-4) <= 0:
            raise ArithmeticError("Invalid exponential inequality")
    # 4^n/binomial(2n,n) <= 2 sqrt(n), by induction.
    zero(4*n*(n+1)+1-(2*n+1)**2)
    root = isqrt(terms)
    if root*root != terms:
        raise ValueError("Use a square truncation for a rational tail")
    tail = Fraction(2, 9*terms*root)
    upper += tail
    # E[asin(rho)^2] = 2/3 - pi^2/36 from the separate angular integration.
    expected_lo = Fraction(2, 3) - pi2_hi/36
    expected_hi = Fraction(2, 3) - pi2_lo/36
    if not (lower < expected_lo <= expected_hi < upper):
        raise ArithmeticError("Independent positive series rejects the closed integral")
    if upper-lower >= tail + Fraction(1, 10**20):
        raise ArithmeticError("Unexpected interval enlargement")
    print(f"Independent {terms}-term positive arcsine integration encloses the exact value; tail <= {tail}.")
    probability_lo = Fraction(1, 8)+3*lower/(2*pi2_hi)
    probability_hi = Fraction(1, 8)+3*upper/(2*pi2_lo)
    scale = 10**8
    lower_integer = (probability_lo*scale).numerator // (probability_lo*scale).denominator
    upper_integer = -((-probability_hi*scale).numerator // (-probability_hi*scale).denominator)
    if not (Fraction(lower_integer, scale) < Fraction(1, 12)+1/pi2_hi
            <= Fraction(1, 12)+1/pi2_lo < Fraction(upper_integer, scale)):
        raise ArithmeticError("Rounded outward probability interval failed")
    print(f"Independent original-measure probability interval: {lower_integer}/{scale} < p_0(pi/2) < {upper_integer}/{scale}.")


def six_colors():
    N = sp.symbols("N", positive=True, integer=True)
    color_coefficients = {
        (0, 1, 2): (1+3/N**2, -3/N-1/N**3),
        (0, 2, 1): (-1+3/N**2, N-2/N-1/N**3),
        (1, 0, 2): (-1+3/N**2, N-2/N-1/N**3),
        (1, 2, 0): (-1+3/N**2, -1/N-1/N**3),
        (2, 0, 1): (-1+3/N**2, -1/N-1/N**3),
        (2, 1, 0): (N**2-3+3/N**2, -1/N**3),
    }
    def matrix_unit_contraction(permutation):
        """Count the free matrix indices, keeping all four external indices."""
        length = len(permutation)
        if length == 0:
            return sp.Integer(0), sp.Integer(1)
        labels = [(side, index) for side in ("i", "j") for index in range(length)]
        external = ("output_first", "input_first", "output_second", "input_second")
        parent = {label: label for label in labels + list(external)}
        def find(label):
            while parent[label] != label:
                label = parent[label]
            return label
        def union(first, second):
            parent[find(first)] = find(second)
        for index in range(length-1):
            union(("j", index), ("i", index+1))
            union(("i", permutation[index]), ("j", permutation[index+1]))
        union("output_first", ("i", 0))
        union("input_first", ("j", length-1))
        union("output_second", ("j", permutation[0]))
        union("input_second", ("i", permutation[-1]))
        external_roots = {find(label) for label in external}
        free = len({find(label) for label in parent} - external_roots)
        if find("output_first") == find("input_first") and find("output_second") == find("input_second"):
            return sp.Integer(0), N**free
        if find("output_first") == find("input_second") and find("output_second") == find("input_first"):
            return N**free, sp.Integer(0)
        raise ArithmeticError((permutation, "unexpected external matrix tensor"))

    for permutation, expected in color_coefficients.items():
        swap = identity = 0
        for retained in product((False, True), repeat=3):
            positions = [index for index in range(3) if retained[index]]
            reduced = tuple(positions.index(index) for index in permutation if retained[index])
            full_swap, full_identity = matrix_unit_contraction(reduced)
            scalar = (-1/N)**(3-len(positions))
            swap += scalar*full_swap
            identity += scalar*full_identity
        zero(swap-expected[0])
        zero(identity-expected[1])
    print("Symbolic-rank matrix-unit contractions and every scalar-generator subtraction passed for all six words.")
    for rank in (2, 3, 4):
        identity = np.eye(rank, dtype=np.int64)
        generators = []
        duals = []
        for i, j in product(range(rank), repeat=2):
            left = np.zeros((rank, rank), dtype=np.int64)
            right = np.zeros((rank, rank), dtype=np.int64)
            left[i, j] = rank
            right[j, i] = rank
            if i == j:
                left -= identity
                right -= identity
            generators.append(left)
            duals.append(right)
        identity_pair = np.eye(rank*rank, dtype=np.int64)
        swap = np.zeros_like(identity_pair)
        for i, j in product(range(rank), repeat=2):
            swap[j*rank+i, i*rank+j] = 1
        values = {permutation: np.zeros_like(identity_pair)
                  for permutation in permutations(range(3))}
        for word in product(range(rank*rank), repeat=3):
            first = generators[word[0]] @ generators[word[1]] @ generators[word[2]]
            if not first.any():
                continue
            for permutation in values:
                second = duals[word[permutation[0]]] @ duals[word[permutation[1]]] @ duals[word[permutation[2]]]
                values[permutation] += np.kron(first, second)
        for permutation, actual in values.items():
            swap_coefficient, identity_coefficient = color_coefficients[permutation]
            expected = (int((rank**6*swap_coefficient).subs(N, rank))*swap
                        + int((rank**6*identity_coefficient).subs(N, rank))*identity_pair)
            if not np.array_equal(actual, expected):
                raise ArithmeticError((rank, permutation, "full color matrix"))
    print("All six complete trace-dual color matrices passed at ranks 2, 3 and 4.")
    return N, color_coefficients


def assemble(N, colors):
    identical = sp.Rational(1, 12) + 1/sp.pi**2
    other = sp.Rational(5, 24) - 1/(2*sp.pi**2)
    zero(2*identical + 4*other - 1)
    zero(identical + 2*other - sp.Rational(1, 2))
    total_swap = total_identity = 0
    for permutation, (swap, identity) in colors.items():
        probability = identical if permutation in ((0, 1, 2), (2, 1, 0)) else other
        total_swap += probability*swap/6
        total_identity += probability*identity/6
    expected_swap = N**2/72 + N**2/(6*sp.pi**2) - sp.Rational(1, 6) + 1/(2*N**2)
    expected_identity = 5*N/72 - N/(6*sp.pi**2) - 1/(4*N) - 1/(6*N**3)
    zero(total_swap - expected_swap)
    zero(total_identity - expected_identity)
    zero(N*total_swap + N**2*total_identity - (N**2-1)*(N**2-4)/(12*N))

    # Comparison target, using the separately established fusion crossing.
    crossing_swap = N**2/16 + 1/(2*N**2)
    crossing_identity = N/48 - 5/(12*N) - 1/(6*N**3)
    remainder = (7*N**2+24)/144 - N**2/(6*sp.pi**2)
    zero(crossing_swap - total_swap - remainder)
    zero(crossing_identity - total_identity + remainder/N)
    print("Six normalized graph weights, complete exchange operator, old double trace and fusion residual passed.")
    print("123 and 321 scalar weights: (1/72 + 1/(6*pi**2))/z**3")
    print("132, 213, 231 and 312 scalar weights: (5/144 - 1/(12*pi**2))/z**3")
    print("The fusion residual is a comparison target; no individual bulk graph is claimed integrated here.")


if __name__ == "__main__":
    correlation_measure()
    angular_integral()
    independent_positive_series()
    assemble(*six_colors())
