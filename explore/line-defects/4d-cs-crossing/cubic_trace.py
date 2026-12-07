"""Replay the two-vertex Wilson integral and the independent three-exchange calculation."""

from itertools import permutations
from math import factorial

import sympy as sp


def zero(value):
    if sp.factor(value) != 0:
        raise ArithmeticError(value)


def bulk_contractions():
    u, v, z1, z2, p, q, d1, d2 = sp.symbols("u v z1 z2 p q d1 d2")
    # Spectral symbols on this line are the barred coordinates. At either
    # vertex take the cross product of the two original external numerators.
    def legs(z, first, second):
        return sp.Matrix([2*(z-z1), 0, -first]).cross(
            sp.Matrix([0, 2*(z-z2), -second]))

    displacement = sp.Matrix([d1, d2, 2*(u-v)])
    original = displacement.dot(legs(u, p, q).cross(legs(v, p-d1, q-d2)))
    f1 = (u-z1)*d1 - (u-v)*p
    f2 = (u-z2)*d2 - (u-v)*q
    zero(original + 8*(z1-z2)*f1*f2)
    zero(-8/(4**4*sp.pi**2*2*sp.pi) + 1/(64*sp.pi**3))

    A, B, k, l, m = sp.symbols("A B k l m", positive=True)
    f, g = l*(1-l), m*(1-m)
    t, w, z = sp.symbols("t w z", real=True)
    zero(A*l*p**2 + A*(1-l)*(p-d1)**2
         - A*(p-(1-l)*d1)**2 - A*f*d1**2)
    zero(f1.subs(p, (1-l)*d1) - d1*(l*u+(1-l)*v-z1))
    sin, cos = sp.symbols("s c", real=True)
    n1, n2 = sp.Matrix([1, 0]), sp.Matrix([cos, sin])
    G = k*sp.eye(2) + A*f*n1*n1.T + B*g*n2*n2.T
    C = k+A*f+B*g
    zero(sp.rem(sp.expand(G.det()-k*C-A*B*f*g*sin**2), cos**2+sin**2-1, cos))
    zero(n1.dot(G.adjugate()*n2) - k*cos)
    h = A*B/(A+B)
    center = (A*(z-l*w)-B*m*w)/(A+B)
    zero(A*(t+l*w-z)**2+B*(t+m*w)**2
         - (A+B)*(t-center)**2-h*((l-m)*w-z)**2)
    zero((center+l*w-z)*(center+m*w) + A*B*((l-m)*w-z)**2/(A+B)**2)
    D = C+h*(l-m)**2
    center_w = h*(l-m)*z/D
    zero(C*w**2+h*((l-m)*w-z)**2 - D*(w-center_w)**2 - h*C*z**2/D)
    zero(((l-m)*center_w-z)**2 - (C*z/D)**2)
    measure = sp.gamma(sp.Rational(3, 2))**-4
    zero((-1/(64*sp.pi**3))*measure*sp.pi*(sp.pi/2)*(-sp.pi**2)-1/(8*sp.pi))

    x, r, a, b, y = sp.symbols("x r a b y", positive=True)
    h0 = x*(1-x)
    det = sp.symbols("Delta", positive=True)
    # Strip the r-independent positive determinant before the scale integral.
    original_scale = r**2 * (r**2*h0)**sp.Rational(5, 2) / r**3 * (
        (r*k)**2*(r*C)**2 / ((r**2*det)**sp.Rational(3, 2)*(r*D)**3))
    zero(original_scale * (D/(h0*C))**3 / r**2
         - k**2/(sp.sqrt(h0)*C*det**sp.Rational(3, 2)))
    zero(sp.integrate(r**2*sp.exp(-b*r), (r, 0, sp.oo)) - 2/b**3)
    # Here a,b are f,g; use the positive square root for 0<x<1.
    share = b*y**2/(a+b*y**2)
    norm = share*a+(1-share)*b
    zero(share*(1-share)*a*b/norm**2 - y**2/(1+y**2)**2)
    zero(sp.diff(share, y)**2*a*b/(share*(1-share)*norm**2) - 4/(1+y**2)**2)
    print("Bulk exterior numerator, two real and two spectral Gaussian moments, scale and line shares passed.")


def angular_primitives():
    x, k, t = sp.symbols("x k t", positive=True)
    b = k**2/4
    Q = x+b*(1-x)**2
    # An antiderivative of 1/sqrt(Q) and endpoint ratio in its logarithm.
    arg = 2*sp.sqrt(b)*sp.sqrt(Q) + 2*b*x + 1-2*b
    zero(sp.diff(arg, x)*sp.sqrt(Q) - sp.sqrt(b)*arg)
    zero(arg.subs(x, 1)/arg.subs(x, 0) - (1+k))
    # Reduce the original v^2/Q^(3/2) integrand to that primitive.
    d = (4*b**2-8*b+2)/(4*b**2-b)
    e = (2-4*b)/(4*b-1)
    zero(1/b*Q + d*Q-(d*x+e)*sp.diff(Q, x)/2 - x**2)
    endpoint = d+e-e/sp.sqrt(b)
    J = 8*(sp.log(1+k)-k+k**2/2)/k**3 - 2/(1+k)
    zero(sp.log(1+k)/(b*sp.sqrt(b)) + endpoint - J)
    # Independent radical occurring in the Gaussian angle density.
    integral_x = (1-sp.sqrt(b))/b-(1-2*b)*sp.log(1+k)/(2*b*sp.sqrt(b))
    zero(sp.diff(Q, x)/(2*b)-(1-2*b)/(2*b)-x)
    for numerator, expected in [(8*t**2, J + 2/(1+k)), (2-4*t**2, integral_x)]:
        zero(sp.integrate(numerator/(1+k*t), (t, 0, 1)) - expected)
    zero(sp.limit(J, k, 0) - sp.Rational(2, 3))
    zero(sp.limit(sp.diff(J, k), k, 0))
    # y=tan(phi/2) in the angular average.
    y, alpha = sp.symbols("y alpha", real=True)
    root = sp.sqrt(1-alpha**2)
    primitive = 2*sp.atan((y+alpha)/root)/root
    zero(sp.diff(primitive, y)-2/(1+2*alpha*y+y**2))
    beta = sp.symbols("beta", real=True)
    primitive2 = beta**2/4+beta*sp.sin(2*beta)/4+sp.cos(2*beta)/8
    zero(sp.trigsimp(sp.diff(primitive2, beta)-beta*sp.cos(beta)**2))
    print("Both quadratic-radical integrals, angular average and spectral-angle primitives passed.")


def independent_exchange_probability():
    x, y, s, c = sp.symbols("x y s c", real=True)
    t1, t2, t3 = x, (1-x)*y, (1-x)*(1-y)
    rho2 = t2*t3/((t1+t2)*(t1+t3))
    # Gaussian whole-plane cross moment for supplementary angle densities.
    h, var = sp.symbols("h var", real=True)
    precision = sp.Matrix([[1, -h], [-h, 1]])/var
    zero(precision.inv()[0, 1] - var*h/(1-h**2))
    zero(precision.det() - (1-h**2)/var**2)
    # Square the positive density after dividing out cos(theta).
    simplex_moment = (1-rho2)**2*rho2/(1-rho2*(1-s**2))**3
    direct = x**2*t2*t3/(x+t2*t3*s**2)**3
    zero(simplex_moment - direct)
    v = sp.symbols("v", positive=True)
    Q = x+(s*v/2)**2*(1-x)**2
    zero((-2/s)*sp.diff(x/sp.sqrt(Q), s)
         - v**2*x*(1-x)**2/(2*Q**sp.Rational(3, 2)))

    theta, delta = sp.symbols("theta delta", real=True)
    # delta=pi/2-theta on the acute interval. Polynomial differentiation
    # avoids branch assumptions when comparing the two separate integrals.
    def derivative(expr):
        return sp.diff(expr, theta)-sp.diff(expr, delta)+c*sp.diff(expr, s)-s*sp.diff(expr, c)

    def trig_zero(expr):
        numerator = sp.cancel(expr.subs(delta, sp.pi/2-theta)).as_numer_denom()[0]
        zero(sp.rem(numerator, c**2+s**2-1, c))

    I0 = (sp.pi**2/4-delta**2)/2
    I2 = sp.pi**2/16-delta**2/4-delta*s*c/2-s**2/4
    angular_D = 4*I0/s-8*I2/s**3
    H = (c*(theta*(sp.pi-theta)-s**2-2*delta*s*c)/s**3-delta)/sp.pi
    trig_zero(H-c*(16*I2/s**3-4*delta/c)/(4*sp.pi))
    trig_zero(derivative(derivative(H)) - 2*derivative(angular_D)/(sp.pi*s))
    for count in range(4):
        ranks = [p for p in permutations(range(3)) if
                 sum(p[i] > p[j] for i in range(3) for j in range(i+1, 3)) == count]
        if len(ranks) != (1, 2, 2, 1)[count]:
            raise ArithmeticError("Missing three-exchange chamber")
        # Identity underlying p_odd = 2 - E[count] - 2(P0 - P3).
        if count % 2 != 2-count-2*(int(count == 0)-int(count == 3)):
            raise ArithmeticError("Inversion-count identity failed")
    print("Independent Gaussian angle density, all six rank chambers and equality of both angular derivatives passed.")
    return H.subs({delta: sp.pi/2-theta, s: sp.sin(theta), c: sp.cos(theta)}), theta


def assemble(H, theta):
    N = sp.symbols("N", positive=True, integer=True)
    # Direct trace of c^3 in the two swap eigenspaces.
    even = N*(N+1)/2*(1-1/N)**3 + N*(N-1)/2*(-1-1/N)**3
    zero(even + 2*(N**2-1)/N)
    increment = N*(N**2-1)
    probability = 6*H-1+3*theta/sp.pi
    traced = even/factorial(3) + increment*(probability/6-H)
    expected = -(N**2-1)/(3*N) + increment*(theta/(2*sp.pi)-sp.Rational(1, 6))
    zero(traced-expected)
    zero(expected.subs(theta, sp.pi/2) - (N**2-1)*(N**2-4)/(12*N))
    zero(expected.subs({N: 3, theta: sp.pi/3}) + sp.Rational(8, 9))
    zero(H.subs(theta, sp.pi/2))
    zero(sp.limit(H, theta, 0) - sp.Rational(1, 6))
    zero(sp.limit(sp.diff(H, theta), theta, 0))
    zero(sp.trigsimp(H+H.subs(theta, sp.pi-theta)))
    print("Traced cubic for symbolic rank and angle, both parallel limits, the right angle and sl(3) at pi/3 passed.")


if __name__ == "__main__":
    bulk_contractions()
    angular_primitives()
    assemble(*independent_exchange_probability())
