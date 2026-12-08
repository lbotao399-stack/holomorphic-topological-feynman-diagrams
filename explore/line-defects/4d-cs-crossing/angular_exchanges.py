"""Exact individual three-exchange Wilson integrals at every transverse angle.

The proof starts with the original exponential mixture, integrates the
conditional triangle angle, and sums both correlation expectations exactly.
Separate rational series bounds check four non-right-angle original integrals.
No full-crossing or determinant-fusion formula is used to find these weights.
"""

from fractions import Fraction
from itertools import permutations
from math import comb, isqrt

import sympy as sp

from perpendicular_exchanges import atan_interval, six_colors


def zero(expression):
    expression = sp.trigsimp(sp.factor(expression))
    if expression != 0:
        expression = sp.simplify(expression)
    if expression != 0:
        raise ArithmeticError(expression)


def no_inversions(theta):
    return (sp.Rational(1, 3) + 1 / sp.pi**2
            + (3*theta**2 - 6*sp.pi*theta + 2*sp.pi**2)
            / (sp.pi**2 * sp.sin(theta)**2)
            + 3*(sp.pi-theta)*sp.cos(theta) / (sp.pi**2*sp.sin(theta))
            - theta*(sp.pi-theta)*(2*sp.pi-theta)*sp.cos(theta)
            / (sp.pi**2*sp.sin(theta)**3))


def probabilities(theta):
    same = no_inversions(theta)
    reverse = no_inversions(sp.pi-theta)
    one = (2 - 3*theta/sp.pi - 2*same + reverse) / 2
    two = (3*theta/sp.pi - 1 + same - 2*reverse) / 2
    return {(0, 1, 2): same, (0, 2, 1): one, (1, 0, 2): one,
            (1, 2, 0): two, (2, 0, 1): two, (2, 1, 0): reverse}


def original_conditional_integral():
    rho = sp.symbols("rho", positive=True)
    beta = sp.symbols("beta", real=True)
    h = sp.symbols("h", real=True)
    gaussian_quadrant = (sp.pi/2 + sp.asin(h)) / sp.sqrt(1-h*h)
    radial_moment = (1/(1-h*h)
                     + h*(sp.pi/2 + sp.asin(h))/(1-h*h)**sp.Rational(3, 2))
    zero(sp.diff(gaussian_quadrant, h) - radial_moment)
    density = ((1-rho*rho)/sp.pi
               * (1/(1-rho*rho*sp.cos(beta)**2)
                  + rho*sp.cos(beta)*sp.acos(-rho*sp.cos(beta))
                  / (1-rho*rho*sp.cos(beta)**2)**sp.Rational(3, 2)))
    cumulative = ((beta + rho*sp.sin(beta)*sp.acos(-rho*sp.cos(beta))
                   / sp.sqrt(1-rho*rho*sp.cos(beta)**2)) / sp.pi)
    primitive = (beta**2-sp.acos(-rho*sp.cos(beta))**2)/(2*sp.pi)
    zero(sp.diff(cumulative, beta)-density)
    zero(sp.diff(primitive, beta)-cumulative)
    zero(cumulative.subs(beta, 0))
    zero(cumulative.subs(beta, sp.pi)-1)
    # Integrate the survival probability of the original conditional angle.
    tail = ((sp.pi-beta)**2 + sp.acos(rho)**2
            - sp.acos(-rho*sp.cos(beta))**2)/(2*sp.pi)
    zero(sp.diff(tail, beta) + 1 - cumulative)
    zero(tail.subs(beta, sp.pi))
    print("Original conditional Gaussian density, cumulative distribution and complete angle-gap integral passed.")


def moment_recurrences():
    a, j = sp.symbols("a j", positive=True)
    summand = (j-a)*(j-a+1)/(j*j*(j+1)**2)
    partial = (a*(a+1)/(j+1)**2 + a*(a-1)/j**2
               + (2*a*a-1)/(j+1) - (2*a*a-1)/j)
    zero(summand-partial)
    zero(a*(a+1)/(a+1)**2 + (2*a*a-1)/(a+1) - (2*a-1))
    tail_sum = sp.symbols("tail_sum")
    current = 2*a*a*tail_sum-2*a+1
    following = 2*(a+1)**2*(tail_sum-1/(a+1)**2)-2*(a+1)+1
    zero(a*a*following-(a+1)**2*current+1)

    n = sp.symbols("n", integer=True, positive=True)
    odd_coefficient = sp.factorial(2*n)/(4**n*sp.factorial(n)**2*(2*n+1))
    square_coefficient = 4**n*sp.factorial(n)**2/(2*n*n*sp.factorial(2*n))
    zero(sp.simplify(odd_coefficient/odd_coefficient.subs(n, n-1)
                     - (2*n-1)**2/(2*n*(2*n+1))))
    zero(sp.simplify(square_coefficient/square_coefficient.subs(n, n-1)
                     - 2*(n-1)**2/(n*(2*n-1))))
    # These coefficient identities combine with the moment recurrence to
    # produce the two displayed first-order equations at every series order.
    previous = sp.symbols("previous")
    odd_moment = (2*n+1)**2*previous/(2*n-1)**2-4/(2*n-1)**2
    odd_ratio = (2*n-1)**2/(2*n*(2*n+1))
    zero(2*n*odd_ratio*odd_moment-(2*n+1)*previous+4/(2*n+1))
    even_moment = n*n*previous/(n-1)**2-1/(n-1)**2
    even_ratio = 2*(n-1)**2/(n*(2*n-1))
    zero((2*n-1)*even_ratio*even_moment-2*n*previous+2/n)

    k = sp.symbols("k", real=True)
    odd_forcing_primitive = ((2*k*k-1)*sp.asin(k)+k*sp.sqrt(1-k*k))/4
    square_forcing_primitive = ((k*k-sp.Rational(1, 2))*sp.asin(k)**2
                                + k*sp.sqrt(1-k*k)*sp.asin(k)-k*k/2)
    zero(sp.diff(odd_forcing_primitive, k)-k*sp.asin(k))
    zero(sp.diff(square_forcing_primitive, k)-2*k*sp.asin(k)**2)
    zero(odd_forcing_primitive.subs(k, 0))
    zero(square_forcing_primitive.subs(k, 0))
    print("Original two-share beta integrals, telescoping moments and both all-order coefficient recurrences passed.")


def exact_expectations():
    phi = sp.symbols("phi", real=True)
    first = ((sp.pi**2/4-phi**2)*sp.sin(phi)/sp.cos(phi)**3
             - sp.tan(phi)-phi*(1+2*sp.tan(phi)**2))
    second = ((sp.pi**2/6-2*phi**2)/sp.cos(phi)**2
              + (sp.pi**2*phi/6-sp.Rational(2, 3)*phi**3)
              * sp.sin(phi)/sp.cos(phi)**3
              - sp.pi**2/6-2*phi*sp.tan(phi)+phi**2)
    zero(sp.sin(phi)*sp.cos(phi)*sp.diff(first, phi)
         - (1+2*sp.sin(phi)**2)*first
         + (2*sp.sin(phi)**2-1)*phi+sp.sin(phi)*sp.cos(phi))
    zero(sp.sin(phi)*sp.cos(phi)*sp.diff(second, phi)
         - (1+2*sp.sin(phi)**2)*second
         - (sp.pi**2/3-2)*sp.sin(phi)**2
         + (2*sp.sin(phi)**2-1)*phi**2
         + 2*phi*sp.sin(phi)*sp.cos(phi))
    zero(first.subs(phi, 0))
    zero(sp.diff(first, phi).subs(phi, 0)-(sp.pi**2/4-2))
    zero(second.subs(phi, 0))
    zero(first.subs(phi, -phi)+first)
    zero(second.subs(phi, -phi)-second)
    zero(sp.limit(first, phi, sp.pi/2, dir="-")-sp.pi/6)
    zero(sp.limit(second, phi, sp.pi/2, dir="-")-(sp.Rational(2, 3)-sp.pi**2/36))
    # Assemble the original conditional tail before any use of H or fusion.
    original = (3/(2*sp.pi**2)
                * (sp.pi*phi+phi**2+sp.pi**2/18+sp.Rational(2, 3)
                   - sp.pi*first-second))
    zero(original-no_inversions(sp.pi/2-phi))
    print("Both exact correlation expectations, unique analytic initial data and their full angular assembly passed.")


def scalar_and_color_checks():
    theta = sp.symbols("theta", real=True)
    values = probabilities(theta)
    zero(sum(values.values())-1)
    inversions = {p: sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3))
                  for p in permutations(range(3))}
    zero(sum(inversions[p]*v for p, v in values.items())-3*theta/sp.pi)
    # Reversal of the second endpoint order, including both mixed pairs.
    reflected = probabilities(sp.pi-theta)
    for permutation, value in values.items():
        zero(value-reflected[tuple(reversed(permutation))])
    identical = sp.Rational(1, 12)+1/sp.pi**2
    mixed = sp.Rational(5, 24)-1/(2*sp.pi**2)
    for permutation, value in values.items():
        zero(value.subs(theta, sp.pi/2)
             - (identical if permutation in ((0, 1, 2), (2, 1, 0)) else mixed))
    zero(sp.limit(no_inversions(theta), theta, 0, dir="+")-1)
    zero(sp.limit(sp.diff(no_inversions(theta), theta), theta, 0, dir="+")+3/sp.pi)
    zero(sp.limit(no_inversions(theta), theta, sp.pi, dir="-"))
    zero(sp.limit(sp.diff(no_inversions(theta), theta), theta, sp.pi, dir="-"))

    H = ((sp.cos(theta)/sp.sin(theta)**3
          * (theta*(sp.pi-theta)-sp.sin(theta)**2
             - 2*(sp.pi/2-theta)*sp.sin(theta)*sp.cos(theta))
          - (sp.pi/2-theta))/sp.pi)
    odd = sum(value for p, value in values.items() if inversions[p] % 2)
    zero(odd-(6*H-1+3*theta/sp.pi))

    N, colors = six_colors()
    swap = sum(values[p]*colors[p][0]/6 for p in values)
    identity = sum(values[p]*colors[p][1]/6 for p in values)
    same, reverse = no_inversions(theta), no_inversions(sp.pi-theta)
    swap_closed = same/3+(N*N/6-sp.Rational(1, 3))*reverse-sp.Rational(1, 6)+1/(2*N*N)
    identity_closed = (-N*same/3+N*reverse/6+N/3-N*theta/(2*sp.pi)
                       +theta/(2*sp.pi*N)-1/(2*N)-1/(6*N**3))
    zero(swap-swap_closed)
    zero(identity-identity_closed)
    # The old exchange trace is an output check; it was not used to solve p0.
    zero(N*swap+N*N*identity
         - (-(N*N-1)/(3*N)+N*(N*N-1)*odd/6))
    zero(swap.subs(theta, sp.pi/2)
         - (N*N/72+N*N/(6*sp.pi**2)-sp.Rational(1, 6)+1/(2*N*N)))
    zero(identity.subs(theta, sp.pi/2)
         - (5*N/72-N/(6*sp.pi**2)-1/(4*N)-1/(6*N**3)))
    print("All six angle weights, inversion count, reflections, endpoints, old parity and full symbolic-rank color operator passed.")


class RationalInterval:
    """Closed rational intervals; every bound below is reproducible exactly."""

    def __init__(self, lower, upper=None):
        self.lower = Fraction(lower)
        self.upper = Fraction(lower if upper is None else upper)
        if self.lower > self.upper:
            raise ArithmeticError("Reversed rational interval")

    @staticmethod
    def coerce(value):
        return value if isinstance(value, RationalInterval) else RationalInterval(value)

    def __add__(self, other):
        other = self.coerce(other)
        return RationalInterval(self.lower+other.lower, self.upper+other.upper)

    __radd__ = __add__

    def __neg__(self):
        return RationalInterval(-self.upper, -self.lower)

    def __sub__(self, other):
        return self + (-self.coerce(other))

    def __rsub__(self, other):
        return self.coerce(other) - self

    def __mul__(self, other):
        other = self.coerce(other)
        endpoints = [a*b for a in (self.lower, self.upper)
                     for b in (other.lower, other.upper)]
        return RationalInterval(min(endpoints), max(endpoints))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = self.coerce(other)
        if other.lower <= 0 <= other.upper:
            raise ArithmeticError("Interval division by zero")
        return self * RationalInterval(1/other.upper, 1/other.lower)

    def __rtruediv__(self, other):
        return self.coerce(other) / self

    def __pow__(self, power):
        if not isinstance(power, int) or power < 0:
            raise ValueError("Only nonnegative integer interval powers")
        result = RationalInterval(1)
        for _ in range(power):
            result *= self
        return result


def rational_pi():
    lower5, upper5 = atan_interval(5, 96)
    lower239, upper239 = atan_interval(239, 32)
    return RationalInterval(16*lower5-4*upper239, 16*upper5-4*lower239)


def rational_sqrt(integer):
    scale = 10**120
    floor = isqrt(integer*scale*scale)
    if not floor*floor < integer*scale*scale < (floor+1)**2:
        raise ArithmeticError("Strict square-root enclosure failed")
    return RationalInterval(Fraction(floor, scale), Fraction(floor+1, scale))


def separate_original_series(square_k, pi, terms=96):
    """Two beta moments per coefficient, without the closed angular answer."""
    k = (RationalInterval(Fraction(1, 2)) if square_k == Fraction(1, 4)
         else rational_sqrt(2)/2)
    first = RationalInterval(0)
    second = RationalInterval(0)
    harmonic_even = Fraction()
    harmonic_odd = Fraction()
    for n in range(terms):
        harmonic_odd += Fraction(1, (2*n+1)**2)
        moment = (Fraction((2*n+1)**2, 2)
                  * (pi*pi/2-4*harmonic_odd)-2*n)
        if not 0 < moment.lower < moment.upper < 1:
            raise ArithmeticError((n, "odd original moment outside (0,1)"))
        coefficient = Fraction(comb(2*n, n), 4**n*(2*n+1))
        first += coefficient*k*square_k**n*moment
    for n in range(1, terms+1):
        harmonic_even += Fraction(1, n*n)
        moment = 2*n*n*(pi*pi/6-harmonic_even)-2*n+1
        if not 0 < moment.lower < moment.upper < 1:
            raise ArithmeticError((n, "even original moment outside (0,1)"))
        coefficient = Fraction(4**n, 2*n*n*comb(2*n, n))
        second += coefficient*square_k**n*moment
    first += RationalInterval(0, 2*k.upper*square_k**terms)
    second += RationalInterval(0, 4*square_k**(terms+1))
    return first, second


def outward_decimal_interval(value, places=24):
    scale = 10**places
    low = (value.lower*scale).__floor__()
    high = (value.upper*scale).__ceil__()
    return f"{low}/{scale} < p_0 < {high}/{scale}"


def independent_off_angle_checks():
    pi = rational_pi()
    root3 = rational_sqrt(3)
    series = {square: separate_original_series(square, pi)
              for square in (Fraction(1, 4), Fraction(1, 2))}
    fractions = (Fraction(1, 3), Fraction(2, 3), Fraction(1, 4), Fraction(3, 4))
    closed = {
        Fraction(1, 3): Fraction(7, 9)+1/(pi*pi)+2/(root3*pi)-40*pi/(81*root3),
        Fraction(2, 3): -Fraction(5, 9)+1/(pi*pi)-1/(root3*pi)+32*pi/(81*root3),
        Fraction(1, 4): Fraction(41, 24)+1/(pi*pi)+9/(4*pi)-21*pi/32,
        Fraction(3, 4): -Fraction(31, 24)+1/(pi*pi)-3/(4*pi)+15*pi/32,
    }
    symbolic_closed = {
        Fraction(1, 3): sp.Rational(7, 9)+1/sp.pi**2+2/(sp.sqrt(3)*sp.pi)-40*sp.pi/(81*sp.sqrt(3)),
        Fraction(2, 3): -sp.Rational(5, 9)+1/sp.pi**2-1/(sp.sqrt(3)*sp.pi)+32*sp.pi/(81*sp.sqrt(3)),
        Fraction(1, 4): sp.Rational(41, 24)+1/sp.pi**2+9/(4*sp.pi)-21*sp.pi/32,
        Fraction(3, 4): -sp.Rational(31, 24)+1/sp.pi**2-3/(4*sp.pi)+15*sp.pi/32,
    }
    for fraction in fractions:
        zero(no_inversions(sp.Rational(fraction.numerator, fraction.denominator)*sp.pi)
             - symbolic_closed[fraction])
        square = Fraction(1, 4) if fraction.denominator == 3 else Fraction(1, 2)
        first, second = series[square]
        if fraction > Fraction(1, 2):
            first = -first
        original = (Fraction(3, 2)/(pi*pi)
                    * (((1-fraction)**2+Fraction(1, 18)-Fraction(1, 4))*pi*pi
                       + Fraction(2, 3)-pi*first-second))
        expected = closed[fraction]
        if not original.lower < expected.lower < expected.upper < original.upper:
            raise ArithmeticError((fraction, "closed value outside original integral enclosure"))
        if original.upper-original.lower >= Fraction(1, 10**27):
            raise ArithmeticError((fraction, "unexpectedly wide integral enclosure"))
        print(f"Independent 96-term original-measure enclosure at theta={fraction}*pi: {outward_decimal_interval(original)}.")
        same, reverse = closed[fraction], closed[1-fraction]
        one = (2-3*fraction-2*same+reverse)/2
        two = (3*fraction-1+same-2*reverse)/2
        if any(value.lower <= 0 for value in (same, one, one, two, two, reverse)):
            raise ArithmeticError((fraction, "uncertified positive ordering weight"))
    print("Four independent off-right-angle integrals and all 24 positive ordering weights passed using rational intervals only.")


if __name__ == "__main__":
    original_conditional_integral()
    moment_recurrences()
    exact_expectations()
    scalar_and_color_checks()
    independent_off_angle_checks()
    print("Complete arbitrary-angle cubic exchange calculation passed; no interacting bulk integral is inferred.")
