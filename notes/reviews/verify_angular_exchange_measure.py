"""Independent rational checks of the original three-exchange angle measure.

The correlation is distributed by 2(1-u)(1-v)/(1-uv)^3 du dv,
with rho^2=u*v. Expanding the positive density gives its integer and
half-integer moments. The original conditional Gaussian angle density gives

    p0(theta) = 3*(pi-theta)^2/(2*pi^2) - 7/24
                + (1 - 3*pi*E[asin(rho*cos(theta))]/2
                     - 3*E[asin(rho*cos(theta))**2]/2)/pi^2.

This program evaluates that original-measure expression by positive series
at cos(theta)=+1/2 and -1/2, without using the proposed elementary formula
to compute the measure. The elementary formulas are evaluated only for the
final enclosure comparisons. Every operation uses exact rational arithmetic.
"""

from fractions import Fraction
from math import comb, isqrt


def point(value):
    value = Fraction(value)
    return value, value


def add(first, second):
    return first[0] + second[0], first[1] + second[1]


def scale(value, interval):
    if value >= 0:
        return value * interval[0], value * interval[1]
    return value * interval[1], value * interval[0]


def multiply(first, second):
    products = [left * right for left in first for right in second]
    return min(products), max(products)


def inverse(interval):
    assert interval[0] * interval[1] > 0
    return 1 / interval[1], 1 / interval[0]


def arctangent_bounds(denominator):
    argument = Fraction(1, denominator)
    lower = sum(((-1) ** index * argument ** (2 * index + 1)
                 / (2 * index + 1) for index in range(34)), Fraction(0))
    return lower, lower + argument ** 69 / 69


def constants():
    pi = add(scale(16, arctangent_bounds(5)),
             scale(-4, arctangent_bounds(239)))
    denominator = 10 ** 45
    integer = isqrt(3 * denominator ** 2)
    square_root_three = (Fraction(integer, denominator),
                         Fraction(integer + 1, denominator))
    assert square_root_three[0] ** 2 < 3 < square_root_three[1] ** 2
    return pi, multiply(pi, pi), square_root_three


def integrated_arcsine_series(pi_squared, terms=20):
    """Integrate both positive power series against the original measure.

    The arcsine coefficients are at most one because binom(2n,n)<=4^n.
    The arcsine-square coefficients start at one and decrease, their ratio
    being (2n)^2/((2n+2)(2n+1)). At argument rho/2, the corresponding tails
    after the retained powers are bounded by 2/(3*4^terms) and 1/(3*4^terms).
    """
    first = point(0)
    for index in range(terms):
        odd = 2 * index + 1
        odd_sum = sum((Fraction(1, (2 * j + 1) ** 2)
                       for j in range(index + 1)), Fraction(0))
        moment = add(scale(Fraction(odd ** 2, 4), pi_squared),
                     point(-2 * odd ** 2 * odd_sum - 2 * index))
        assert 0 < moment[0] <= moment[1] < 1
        coefficient = Fraction(comb(2 * index, index),
                               4 ** index * odd * 2 ** odd)
        first = add(first, scale(coefficient, moment))
    first = first[0], first[1] + Fraction(2, 3 * 4 ** terms)

    second = point(0)
    for index in range(1, terms + 1):
        reciprocal_sum = sum((Fraction(1, j ** 2)
                              for j in range(1, index + 1)), Fraction(0))
        moment = add(scale(Fraction(index ** 2, 3), pi_squared),
                     point(-2 * index ** 2 * reciprocal_sum - 2 * index + 1))
        assert 0 < moment[0] <= moment[1] < 1
        coefficient = Fraction(1, 2 * index ** 2 * comb(2 * index, index))
        second = add(second, scale(coefficient, moment))
    second = second[0], second[1] + Fraction(1, 3 * 4 ** terms)
    return first, second


def main():
    pi, pi_squared, square_root_three = constants()
    first, second = integrated_arcsine_series(pi_squared)
    positive_primitive = add(scale(Fraction(1, 2), multiply(pi, first)),
                             scale(Fraction(1, 2), second))
    negative_primitive = add(scale(Fraction(-1, 2), multiply(pi, first)),
                             scale(Fraction(1, 2), second))
    original_measures = (
        add(point(Fraction(3, 8)),
            multiply(add(point(1), scale(-3, positive_primitive)), inverse(pi_squared))),
        add(point(Fraction(-1, 8)),
            multiply(add(point(1), scale(-3, negative_primitive)), inverse(pi_squared))),
    )

    reciprocal_root = inverse(square_root_three)
    candidate_values = (
        add(add(point(Fraction(7, 9)), inverse(pi_squared)),
            add(scale(2, multiply(inverse(pi), reciprocal_root)),
                scale(Fraction(-40, 81), multiply(pi, reciprocal_root)))),
        add(add(point(Fraction(-5, 9)), inverse(pi_squared)),
            add(scale(-1, multiply(inverse(pi), reciprocal_root)),
                scale(Fraction(32, 81), multiply(pi, reciprocal_root)))),
    )
    for angle, original, candidate in zip(
            ("pi/3", "2*pi/3"), original_measures, candidate_values):
        assert original[0] < candidate[0] <= candidate[1] < original[1]
        denominator = 10 ** 12
        lower = Fraction(original[0].numerator * denominator // original[0].denominator,
                         denominator)
        upper = Fraction(-((-original[1].numerator * denominator) // original[1].denominator),
                         denominator)
        print(f"{lower} < p0({angle}) < {upper}")
    print("Both elementary values are strictly inside independently integrated rational intervals.")


if __name__ == "__main__":
    main()
