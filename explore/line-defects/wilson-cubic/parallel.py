"""Exact transverse Fourier response and the parallel-pair crossing check."""
from math import factorial

import sympy as sp
from flint import acb, arb, ctx


def fourier_jet(order, longitudinal_phase, radial_phase):
    """Degree <= order Taylor integral; both phases refer to the physical displacement."""
    total = 0
    for j in range(order+1):
        for k in range(order-j+1):
            half = sp.Rational(k, 2)
            moment = sp.gamma(1+j+half)*sp.gamma(1+half)/factorial(1+j+k)
            total += (moment*(sp.I*longitudinal_phase)**j*(-radial_phase)**k
                      /(factorial(j)*factorial(k)))
    return sp.expand(total)


def fourier_check():
    y, b, z, d = sp.symbols("y b zbar dbar")
    # Coefficient of dy wedge dbar(z) in the two numerators of P'.
    assert sp.expand(sp.det(sp.Matrix([[2*z, -y], [2*(z-d), b-y]]))-2*(b*z-y*d)) == 0
    u = sp.Symbol("u", positive=True)
    assert sp.expand(b*(z+u*d)-(y+u*b)*d-(b*z-y*d)) == 0
    mass, momentum = sp.symbols("m k", positive=True)
    # From the 3d transform of 1/(r^2+m^2), differentiate twice in m^2.
    one = 2*sp.pi**2*sp.exp(-mass*momentum)/momentum
    two = -sp.diff(one, mass)/(2*mass)
    three = -sp.diff(two, mass)/(4*mass)
    assert sp.simplify(three-sp.pi**2*(1+mass*momentum)*sp.exp(-mass*momentum)/(4*mass**3)) == 0
    assert sp.simplify(sp.diff(three, momentum)/momentum
                       + sp.pi**2*sp.exp(-mass*momentum)/(4*mass)) == 0

    ctx.prec = 128
    # d=(0,1,0), p=(1,0,0). The two alternating sums enclose the
    # imaginary coefficient. Independently integrate the entire angular form.
    def value(order):
        exact = fourier_jet(order, 0, 1)/4
        return (arb(str(exact.coeff(sp.pi)))*arb.pi()
                + arb(str(exact.subs(sp.pi, 0))))
    lower, upper = value(13), value(12)
    pi = acb.pi()
    def angular(s, analytic):
        cosine = (s*pi/2).cos()
        return pi*cosine*(-cosine/2).exp()/8
    independent = acb.integral(angular, 0, 1)
    assert independent.imag.is_zero() and lower < independent.real < upper
    assert upper-lower < arb("1/10000000000000")
    print("Pure topological momentum, imaginary part times 10^15 between",
          (lower*10**15).lower().floor().unique_fmpz(), "and",
          (upper*10**15).upper().ceil().unique_fmpz())
    for phase in (0, 1, -1):
        # Reversing Fourier momentum gives the conjugate of the scalar integral.
        assert sp.conjugate(fourier_jet(8, phase, 2)) == fourier_jet(8, -phase, 2)


def crossing_check():
    a, b, t, v = sp.symbols("a b t v", positive=True)
    radial = -1/sp.sqrt(t**2+b**2*v)+b**2*v/(3*(t**2+b**2*v)**sp.Rational(3, 2))
    assert sp.simplify(sp.diff(radial, t)-t**3/(t**2+b**2*v)**sp.Rational(5, 2)) == 0
    assert sp.simplify(radial.subs(t, 0)+2/(3*b*sp.sqrt(v))) == 0
    cubic = b*(3*a**2+2*b**2*v)/(a**2+b**2*v)**sp.Rational(3, 2)
    assert sp.simplify(sp.diff(cubic, b) - 3*a**4/(a**2+b**2*v)**sp.Rational(5, 2)) == 0
    assert sp.limit(cubic, b, 0) == 0 and sp.limit(cubic, b, sp.oo) == 2/sp.sqrt(v)
    print("Parallel-pair cubic derivative cancels the ordered exchange density for all separations.")


if __name__ == "__main__":
    fourier_check()
    crossing_check()
