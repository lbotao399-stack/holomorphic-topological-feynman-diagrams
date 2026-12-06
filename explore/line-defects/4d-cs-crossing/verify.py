"""Exact checks of the straight Wilson crossing in the CWY flat gauge."""
from itertools import combinations, permutations
from math import factorial

import sympy as sp


def require_zero(value):
    if sp.simplify(value) != 0:
        raise ArithmeticError(f"Nonzero residual: {value}")


def exchange_and_ordering():
    radius, a, b, u, v = sp.symbols("r a b u v", positive=True)
    # Positive a = |z|. The density is multiplied by z for these checks.
    require_zero(sp.integrate(2 * a**2 * radius / (a**2 + radius**2)**2,
                              (radius, 0, sp.oo)) - 1)
    # Complete the square for the convolution of two exponentials in the
    # two Schwinger parameters. Scales change the radial law, not the angle.
    x, d = sp.symbols("x d", real=True)
    require_zero(u*x**2 + v*(x-d)**2
                 - (u+v)*(x-v*d/(u+v))**2 - u*v*d**2/(u+v))
    require_zero(sp.integrate(2*a**4*b*radius / (sp.pi*(a**2+b*radius**2)**3),
                              (radius, 0, sp.oo)) - 1/(2*sp.pi))
    # Integrate s>0, t>0 for a normalized relative Gaussian. Substitute
    # t=s*x and integrate s ds first. Each Schwinger scale cancels.
    theta, scale, ratio = sp.symbols("theta scale ratio", positive=True)
    quadratic = (ratio-sp.cos(theta))**2 + sp.sin(theta)**2
    radial = sp.integrate(radius*sp.exp(-scale*b*radius**2), (radius, 0, sp.oo))
    require_zero((scale*sp.sin(theta)*radial/sp.pi).subs(b, quadratic)
                 - sp.sin(theta)/(2*sp.pi*quadratic))
    primitive = sp.atan((ratio-sp.cos(theta))/sp.sin(theta))/(2*sp.pi)
    require_zero(sp.diff(primitive, ratio) - sp.sin(theta)/(2*sp.pi*quadratic))
    # The lower endpoint is (theta-pi/2)/(2*pi), on the principal branch.
    require_zero(sp.trigsimp(sp.tan(theta-sp.pi/2) + sp.cos(theta)/sp.sin(theta)))
    require_zero(sp.Rational(1, 4)-(theta-sp.pi/2)/(2*sp.pi) - (sp.pi-theta)/(2*sp.pi))
    for multiple in (sp.Rational(1, 6), sp.Rational(1, 4), sp.Rational(1, 3),
                     sp.Rational(1, 2), sp.Rational(2, 3), sp.Rational(3, 4),
                     sp.Rational(5, 6)):
        result = sp.Rational(1, 4) - primitive.subs({ratio: 0, theta: multiple*sp.pi})
        require_zero(result - (1-multiple)/2)
    print("Single exchange and difference density normalized; both angular sectors passed.")


def fourier():
    angle, k, ell = sp.symbols("theta k ell", real=True)
    change = sp.Matrix([[1, -sp.cos(angle)], [0, -sp.sin(angle)]])
    momentum = change.T.inv() * sp.Matrix([k, ell])
    require_zero(sp.trigsimp(momentum.dot(momentum)
                             - (k**2+2*k*ell*sp.cos(angle)+ell**2)/sp.sin(angle)**2))
    a, p, w, t = sp.symbols("a p w t", positive=True)
    # u=(p/2a)*exp(w) gives K_1 directly by its cosh integral.
    schwinger = p*sp.exp(w)/(2*a)
    require_zero((a**2*schwinger + p**2/(4*schwinger)
                  - a*p*sp.cosh(w)).rewrite(sp.exp))
    require_zero((sp.diff(schwinger, w) + sp.diff(schwinger, w).subs(w, -w)
                  - p*sp.cosh(w)/a).rewrite(sp.exp))
    require_zero(sp.integrate(a**2*sp.exp(-a**2*t), (t, 0, sp.oo)) - 1)
    print("Fourier covector, Bessel integral and zero-momentum normalization passed.")


def exterior_zeros():
    # Ordered one-forms dx,dy,dbar(z) at the bulk vertex. Use different
    # endpoint positions on one line and an arbitrary tangent (c,s).
    x, y, bar_z, c, s, t1, t2 = sp.symbols("x y bar_z c s t1 t2")
    moving_forms = []
    for t in (t1, t2):
        dx, dy = x-c*t, y-s*t
        propagator = sp.Matrix([[0, 2*bar_z, -dy], [-2*bar_z, 0, dx], [dy, -dx, 0]])
        moving_forms.append(sp.Matrix([[c, s, 0]]) * propagator)
    for i, j in combinations(range(3), 2):
        require_zero(moving_forms[0][i]*moving_forms[1][j]
                     - moving_forms[0][j]*moving_forms[1][i])
    # Build the double edge on both integration points (six independent
    # one-forms) before wedging. This includes every bidegree at the ends.
    difference = sp.eye(3).row_join(-sp.eye(3))
    matrix = difference.T * propagator * difference
    for i, j, k, ell in combinations(range(6), 4):
        require_zero(matrix[i,j]*matrix[k,ell] - matrix[i,k]*matrix[j,ell]
                     + matrix[i,ell]*matrix[j,k])
    print("Three repeated-tangent minors and all 15 double-edge four-form components vanish.")


def check_colours(n):
    def unit(i, j):
        return sp.SparseMatrix(n, n, {(i, j): 1})

    pairs = [(unit(i, j), unit(j, i)) for i in range(n) for j in range(n) if i != j]
    cartan = [unit(i, i)-unit(i+1, i+1) for i in range(n-1)]
    inverse = sp.Matrix([[(x*y).trace() for y in cartan] for x in cartan]).inv()
    for i, x in enumerate(cartan):
        dual = sum((inverse[i, j]*y for j, y in enumerate(cartan)), sp.zeros(n))
        pairs.append((x, dual))
    tensor = sp.kronecker_product
    zero = sp.SparseMatrix(n*n, n*n, {})
    flip = sp.SparseMatrix(n*n, n*n, {(n*i+j, n*j+i): 1 for i in range(n) for j in range(n)})
    casimir = sum((tensor(x, y) for x, y in pairs), zero)
    if casimir != flip - sp.eye(n*n)/n:
        raise ArithmeticError(f"Invalid trace-dual basis for sl({n}).")
    same, opposite = zero, zero
    for x, xd in pairs:
        for y, yd in pairs:
            left = x*y
            if left.is_zero_matrix:
                continue
            same += tensor(left, xd*yd)
            opposite += tensor(left, yd*xd)
    if same != casimir**2 or opposite-same != n*casimir:
        raise ArithmeticError(f"Ordered trace-dual colors failed for sl({n}).")


if __name__ == "__main__":
    exchange_and_ordering()
    fourier()
    exterior_zeros()
    for size in range(2, 6):
        check_colours(size)
    # Fix the first ordering. Every labelled ordering on the second line
    # has exactly one sorting permutation, including both order-two chambers.
    for order in range(1, 8):
        pairings = set()
        for ranking in permutations(range(order)):
            inverse = tuple(ranking.index(i) for i in range(order))
            if tuple(ranking[i] for i in inverse) != tuple(range(order)):
                raise ArithmeticError("Invalid endpoint pairing.")
            pairings.add(inverse)
        if len(pairings) != factorial(order):
            raise ArithmeticError("Missing order chamber.")
    print("Both colors in trace-dual sl(2) through sl(5) and abelian order chambers through seven passed.")
