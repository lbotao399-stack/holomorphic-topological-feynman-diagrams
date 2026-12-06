"""Finite beta and rational primitives for one or two local resistances."""

import sympy as sp

from response import rational


def scalar_integral(fibre, word=(), *, first=0):
    """Integrate the complete original current density with at most two unfixed times."""
    size = len(fibre.local)
    if size not in (1, 2) or first not in range(size):
        raise ValueError(
            "Choose one or two local resistances and an original local coordinate."
        )
    numerator, factors = fibre.integrand(word)
    if not numerator:
        return sp.Integer(0)
    if len(factors) != 1:
        raise ValueError("A single original Kirchhoff denominator is required.")
    denominator, q = factors[0]
    # The sector validator checks all simultaneous boundaries of the complete numerator.
    from partial_integral import PositiveFibre

    PositiveFibre(numerator.to_dict(), [(denominator.to_dict(), q)])
    x, y, s = sp.symbols("x y s", positive=True)
    variables = (x,) if size == 1 else ((x, y) if first == 0 else (y, x))

    def expression(polynomial):
        return sp.Add(
            *(
                sp.Rational(rational(c))
                * sp.prod(v ** int(k) for v, k in zip(variables, exponent))
                for exponent, c in polynomial.to_dict().items()
            )
        )

    P = sp.Poly(expression(numerator), x)
    U = sp.Poly(expression(denominator), x)
    A, B = U.nth(0), U.nth(1)
    if U.degree() != 1 or A == 0 or B == 0:
        raise ArithmeticError(
            "An integrable nonzero original numerator requires both Kirchhoff coefficients."
        )
    q = sp.Rational(q)
    terms = []
    for (j,), coefficient in P.terms():
        if not j + 1 < q:
            raise ArithmeticError("The local beta integral diverges at infinity.")
        terms.append(
            coefficient
            * A ** (j + 1 - q)
            / B ** (j + 1)
            * sp.factorial(j)
            * sp.gamma(q - j - 1)
            / sp.gamma(q)
        )
    after = sp.factor(sum(terms))
    if size == 1:
        return sp.simplify(after)
    a0, a1 = A.subs(y, 0), A.diff(y)
    if A.diff(y, 2) != 0 or B.diff(y, 2) != 0:
        raise ArithmeticError("The Kirchhoff polynomial is not multiaffine.")
    if q.q == 2 and a1 != 0:
        integrand = sp.factor(2 * s / a1 * after.subs(y, (s**2 - a0) / a1))
        lower, variable = sp.sqrt(a0), s
    else:
        integrand = after
        lower, variable = sp.Integer(0), y
    if not integrand.is_rational_function(variable):
        raise ArithmeticError("The local square root was not rationalized.")
    primitive = sp.integrals.rationaltools.ratint(integrand, variable, real=True)
    if sp.cancel(sp.diff(primitive, variable) - integrand) != 0:
        raise ArithmeticError("The proposed local primitive fails differentiation.")
    value = sp.limit(primitive, variable, sp.oo) - sp.limit(
        primitive, variable, lower, dir="+"
    )
    # Keep small logarithms separate. Combining a rational multiple of a
    # logarithm with another can create integers with thousands of digits.
    return sp.expand(sp.expand_log(value))
