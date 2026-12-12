"""Original ordered two-vertex bulk integrals at all transverse angles.

The final fusion comparison is explicitly a nonzero residual.  It is never
used to determine either scalar graph integral or either complete color.
"""

from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from angular_exchanges import (RationalInterval, no_inversions,
                               rational_pi, rational_sqrt,
                               separate_original_series)


def zero(expression):
    expression = sp.trigsimp(sp.factor(expression))
    if expression != 0:
        expression = sp.simplify(expression)
    if expression != 0:
        raise ArithmeticError(expression)


def H(theta):
    return ((sp.cos(theta)/sp.sin(theta)**3
             * (theta*(sp.pi-theta)-sp.sin(theta)**2
                - 2*(sp.pi/2-theta)*sp.sin(theta)*sp.cos(theta))
             - (sp.pi/2-theta))/sp.pi)


def signed_bulk(theta):
    return (sp.Rational(1, 6)-theta/sp.pi+(theta**2-1)/sp.pi**2
            + (-sp.pi**2/3+2*sp.pi*theta-2*theta**2)
            / (sp.pi**2*sp.sin(theta)**2)
            + theta*(sp.pi-theta)*(sp.pi-2*theta)*sp.cos(theta)
            / (3*sp.pi**2*sp.sin(theta)**3)
            - (sp.pi-2*theta)*sp.cos(theta)/(sp.pi**2*sp.sin(theta)))


def gaussian_ordering():
    alpha, beta, k = sp.symbols("alpha beta k", positive=True)
    c, s = sp.symbols("c s", real=True)
    u1, u2 = sp.Matrix([1, 0]), sp.Matrix([c, s])
    n1, n2 = sp.Matrix([0, 1]), sp.Matrix([-s, c])
    precision = k*sp.eye(2)+alpha*n1*n1.T+beta*n2*n2.T
    determinant = k*(k+alpha+beta)+alpha*beta*s*s
    C = k+alpha+beta

    def trigonometric_zero(expression):
        numerator = sp.cancel(expression).as_numer_denom()[0]
        zero(sp.rem(numerator, c*c+s*s-1, c))

    trigonometric_zero(precision.det()-determinant)
    covariance = precision.adjugate()/(2*determinant)
    targets = (
        (u1.dot(covariance*u1)+1/(2*alpha), C*(k+alpha)/(2*alpha*determinant)),
        (u2.dot(covariance*u2)+1/(2*beta), C*(k+beta)/(2*beta*determinant)),
        (u1.dot(covariance*u2), C*c/(2*determinant)),
        (n1.dot(covariance*n2), k*c/(2*determinant)),
        (n1.dot(covariance*u1), beta*s*c/(2*determinant)),
        (n2.dot(covariance*u2), -alpha*s*c/(2*determinant)),
        (n1.dot(covariance*u2), s*(k+beta)/(2*determinant)),
        (n2.dot(covariance*u1), -s*(k+alpha)/(2*determinant)),
    )
    for actual, expected in targets:
        trigonometric_zero(actual-expected)

    D = (k+alpha)*(k+beta)-alpha*beta*c*c
    # The covariance correction in twice-integrated Gaussian integration by
    # parts, divided by sqrt(alpha*beta/((k+alpha)*(k+beta))).
    corrected = (-s*s*(alpha*beta*c*c+(k+alpha)*(k+beta))/(2*C*D)
                 +alpha*beta*s*s*c*c/(C*D))
    zero(corrected+s*s/(2*C))
    # Direct perpendicular factorization: each pair contributes
    # E[X sign(X+noise)] = sqrt(2/pi)*var(X)/sqrt(var(X)+var(noise)).
    variance_x, variance_y = 1/(2*(k+beta)), 1/(2*(k+alpha))
    first_squared = 2/sp.pi*variance_x**2/(variance_x+1/(2*alpha))
    second_squared = 2/sp.pi*variance_y**2/(variance_y+1/(2*beta))
    zero(first_squared-alpha/(sp.pi*(k+beta)*C))
    zero(second_squared-beta/(sp.pi*(k+alpha)*C))
    zero(sp.pi**2/((k+alpha)*(k+beta))*first_squared*second_squared
         - alpha*beta/(C*C*(k+alpha)**2*(k+beta)**2))
    # The negative sign follows from d1=R_y and d2=-R_x.
    print("Original endpoint noises, all eight covariances, signed Gaussian moment and perpendicular factorization passed.")


def schwinger_changes():
    f, g, q, t, r, x = sp.symbols("f g q t r x", positive=True)
    share = q*g/(f*(1-q)+q*g)
    a = share*f+(1-share)*g
    zero(share*f/a-q)
    zero((1-share)*g/a-(1-q))
    zero(f*g*sp.diff(share, q)/a**2-1)
    zero(f*g*sp.diff(share, q)**2/(share*(1-share)*a**2)-1/(q*(1-q)))
    scale_rate = sp.symbols("scale_rate", positive=True)
    zero(sp.integrate(r*r*sp.exp(-scale_rate*r), (r, 0, sp.oo))-2/scale_rate**3)

    rho, u = sp.symbols("rho u", positive=True)
    t_from_u = (u-1)/2
    # dt/drho=-2q(1-q)/(u*rho^3), from t(t+1)=q(1-q)(rho^-2-1).
    relation = t*(t+1)-q*(1-q)*(rho**-2-1)
    zero(sp.diff(relation, rho)+sp.diff(relation, t)*(-2*q*(1-q)/((2*t+1)*rho**3)))
    signed_second_weight = 2*t_from_u/(u*rho*(t_from_u+1)**2)
    zero(signed_second_weight-4*(u-1)/(rho*u*(u+1)**2))
    signed_first_weight = 2*t_from_u**2/(q*(1-q)*u*(t_from_u+1))
    numerator = sp.cancel(signed_first_weight
                          - (1-rho*rho)/rho*signed_second_weight).as_numer_denom()[0]
    zero(sp.rem(numerator, u*u-1-4*q*(1-q)*(rho**-2-1), u))
    zero((u-1)/(u*(u+1)**2)+1/u-1/(u+1)-2/(u+1)**2)

    # The q integral, using the two displayed elementary primitives.
    sigma = sp.sqrt(1-rho*rho)
    L1 = -sp.log(rho)/sigma
    L2 = 1/(2*rho*sigma)+rho*sp.log(rho)/sigma**3
    zero(L2+sp.diff(L1, rho)+1/(2*rho*sigma))
    integrated_weight = 4*rho/sigma*(L1-2*rho*L2)
    density = 4*rho/(1-rho*rho)**3*(-(1+rho*rho)*sp.log(rho*rho)-2*(1-rho*rho))
    zero(integrated_weight-(1-rho*rho)*density/2)
    # Half-angle rational primitive for L1.
    y = sp.symbols("y", real=True)
    primitive = 2/sp.sqrt(1-rho*rho)*sp.atanh(y*sp.sqrt((1-rho)/(1+rho)))
    zero(sp.diff(primitive, y)-2/((1+rho)-(1-rho)*y*y))
    zero((1+(1-rho)/(1+rho))/(1-(1-rho)/(1+rho))-1/rho)
    print("Scale/line-share changes, signed rho Jacobian and complete original-bulk correlation marginal passed.")


def exact_moment_sum():
    j = sp.symbols("j", positive=True, integer=True)
    moment = sp.symbols("moment")
    preceding = ((j-1)**2*moment+1)/(j*j)
    following = ((j+1)**2*moment-1)/(j*j)
    zero(preceding-2*moment+following-2*moment/(j*j))
    coefficient = 4**j*sp.factorial(j)**2/(2*j*j*sp.factorial(2*j))
    next_coefficient = coefficient.subs(j, j+1)
    zero(sp.simplify((j+1)*(2*j+1)*next_coefficient-2*j*j*coefficient))
    x = sp.symbols("x", real=True)
    zero(sp.diff(sp.asin(x)**2, x, 2)/2-1/(1-x*x)
         - x*sp.asin(x)/(1-x*x)**sp.Rational(3, 2))
    rho, c = sp.symbols("rho c", real=True)
    zero(((1-rho*rho)**2/rho**2+(1-c*c)*(1-rho*rho))/(1-c*c*rho*rho)
         -(1-rho*rho)/rho**2)
    theta = sp.symbols("theta", real=True)
    phi = sp.pi/2-theta
    original_square = ((sp.pi**2/6-2*phi**2)/sp.sin(theta)**2
                       +(sp.pi**2*phi/6-sp.Rational(2, 3)*phi**3)*sp.cos(theta)/sp.sin(theta)**3
                       -sp.pi**2/6-2*phi*sp.cos(theta)/sp.sin(theta)+phi**2)
    zero(signed_bulk(theta)-(sp.Rational(1, 12)-1/sp.pi**2+original_square/sp.pi**2))
    zero(signed_bulk(theta)-(sp.Rational(7, 18)-theta/sp.pi+theta*theta/sp.pi**2
                            -1/(3*sp.pi**2)-(no_inversions(theta)+no_inversions(sp.pi-theta))/3))
    zero(signed_bulk(sp.pi-theta)-signed_bulk(theta))
    zero(H(sp.pi-theta)+H(theta))
    zero(signed_bulk(sp.pi/2)-(sp.Rational(1, 12)-1/sp.pi**2))
    zero((H(sp.pi/2)+signed_bulk(sp.pi/2))/4-(sp.Rational(1, 48)-1/(4*sp.pi**2)))
    zero(sp.limit(signed_bulk(theta), theta, 0, dir="+")
         -(sp.Rational(1, 18)-1/(3*sp.pi**2)))
    zero((sp.Rational(1, 6)+sp.Rational(1, 18)-1/(3*sp.pi**2))/4
         -(sp.Rational(1, 18)-1/(12*sp.pi**2)))
    zero((sp.Rational(1, 6)-sp.Rational(1, 18)+1/(3*sp.pi**2))/4
         -(sp.Rational(1, 36)+1/(12*sp.pi**2)))
    print("All-order moment second differences, complete signed bulk sum and both angular chamber formulas passed.")


def perpendicular_integral():
    t, q, v = sp.symbols("t q v", positive=True)
    primitive = (sp.log(t+q)-sp.log(t+1-q))/(2*t+1)
    zero(sp.diff(primitive, q)-1/((t+q)*(t+1-q)))
    zero(primitive.subs(q, 1)-primitive.subs(q, 0)-2*sp.log((t+1)/t)/(2*t+1))
    # On 0<v<1 the logarithm's argument is exactly 1/v, positive.
    # Simplify that argument before expanding logs, avoiding a spurious
    # log(1-v)+log(-1/(v-1)) branch expression in symbolic arithmetic.
    zero(sp.cancel(((t+1)/t).subs(t, v/(1-v)))-1/v)
    rational_weight = 2*t/((2*t+1)*(t+1)**2)
    zero(sp.cancel(rational_weight.subs(t, v/(1-v))*sp.diff(v/(1-v), v))
         *(-sp.log(v))+2*v*sp.log(v)/(1+v))
    zero(v/(1+v)-1+1/(1+v))
    zero(-sp.Rational(1, 8)/sp.pi**2*(2-sp.pi**2/6)
         -(sp.Rational(1, 48)-1/(4*sp.pi**2)))
    print("Separate perpendicular original integral: both integrations give 2-pi^2/6, with the correct 1/(8*pi^2) factor.")


def color_words():
    N = sp.symbols("N", integer=True, positive=True)

    def word_contraction(order, second):
        labels = [(i, side) for i in range(4) for side in (0, 1)] + ["oi", "ii", "oj", "ij"]
        parent = {i: i for i in labels}
        def find(i):
            while parent[i] != i:
                i = parent[i]
            return i
        def union(a, b):
            parent[find(a)] = find(b)
        for a, b in zip(order, order[1:]+order[:1]):
            union((a, 1), (b, 0))
        def dual_word(word, output, input_):
            union(output, (word[0], 1))
            union(input_, (word[-1], 0))
            for a, b in zip(word, word[1:]):
                union((a, 0), (b, 1))
        dual_word([0, 2], "oi", "ii")
        dual_word(second, "oj", "ij")
        external = {find(i) for i in ("oi", "ii", "oj", "ij")}
        free = len({find(i) for i in labels}-external)
        if find("oi") == find("ii") and find("oj") == find("ij"):
            return 0, N**free
        if find("oi") == find("ij") and find("oj") == find("ii"):
            return N**free, 0
        raise ArithmeticError("Unexpected external color tensor")

    trace_words = [([0, 1, 2, 3], 1), ([0, 1, 3, 2], -1),
                   ([1, 0, 2, 3], -1), ([1, 0, 3, 2], 1)]
    expected = ((2, -2*N), (2-N*N, -N))
    for second, target in zip(([1, 3], [3, 1]), expected):
        actual = [0, 0]
        for order, sign in trace_words:
            contraction = word_contraction(order, second)
            actual = [a+sign*b for a, b in zip(actual, contraction)]
        for a, b in zip(actual, target):
            zero(a-b)
        zero(N*actual[0]+N*N*actual[1]+2*N*(N*N-1))

    for rank in (2, 3, 4):
        units = []
        duals = []
        for i, j in product(range(rank), repeat=2):
            matrix = np.zeros((rank, rank), dtype=np.int64)
            matrix[i, j] = 1
            units.append(matrix)
            duals.append(matrix.T)
        number = rank*rank
        commutators = [[units[a]@units[b]-units[b]@units[a] for b in range(number)]
                       for a in range(number)]
        products = [[duals[a]@duals[b] for b in range(number)] for a in range(number)]
        actual = [np.zeros((number, number), dtype=np.int64) for _ in range(2)]
        for a, b, d, e in product(range(number), repeat=4):
            coefficient = int(np.trace(commutators[a][b]@commutators[d][e]))
            if coefficient:
                actual[0] += coefficient*np.kron(products[a][d], products[b][e])
                actual[1] += coefficient*np.kron(products[a][d], products[e][b])
        swap = np.zeros((number, number), dtype=np.int64)
        identity = np.eye(number, dtype=np.int64)
        for i, j in product(range(rank), repeat=2):
            swap[j*rank+i, i*rank+j] = 1
        for matrix, (swap_coefficient, identity_coefficient) in zip(actual, expected):
            target = (int(sp.sympify(swap_coefficient).subs(N, rank))*swap
                      +int(sp.sympify(identity_coefficient).subs(N, rank))*identity)
            if not np.array_equal(matrix, target):
                raise ArithmeticError((rank, "full ordered bulk color"))
    print("Both full bulk colors derived at symbolic rank and independently checked entry by entry at ranks 2,3,4.")
    return N


def independent_scalar_checks():
    pi, root3 = rational_pi(), rational_sqrt(3)
    for angle, square, closed in (
        (Fraction(1, 3), Fraction(1, 4), Fraction(5, 54)-1/(pi*pi)+8*pi/(243*root3)-1/(3*root3*pi)),
        (Fraction(1, 4), Fraction(1, 2), Fraction(1, 16)+pi/16-1/(2*pi)-1/(pi*pi)),
    ):
        _, square_expectation = separate_original_series(square, pi)
        original = Fraction(1, 12)-1/(pi*pi)+square_expectation/(pi*pi)
        if not original.lower < closed.lower < closed.upper < original.upper:
            raise ArithmeticError((angle, "bulk closed value rejected by original positive series"))
        if original.upper-original.lower > Fraction(1, 10**27):
            raise ArithmeticError("Bulk original-measure interval too wide")
        scale = 10**24
        low, high = (original.lower*scale).__floor__(), (original.upper*scale).__ceil__()
        print(f"Independent signed bulk enclosure at theta={angle}*pi: {low}/{scale} < S < {high}/{scale}.")
    print("Independent original-measure bulk summations pass at two acute angles and both reflected angles.")


def consistency_and_residual(N):
    theta = sp.symbols("theta", real=True)
    same = (H(theta)+signed_bulk(theta))/4
    opposite = (H(theta)-signed_bulk(theta))/4
    bulk_swap = 2*same+(2-N*N)*opposite
    bulk_identity = -2*N*same-N*opposite
    zero(N*bulk_swap+N*N*bulk_identity+N*(N*N-1)*H(theta))
    zero(bulk_swap-(H(theta)*(4-N*N)+N*N*signed_bulk(theta))/4)
    zero(bulk_identity-(-3*N*H(theta)-N*signed_bulk(theta))/4)
    zero(bulk_swap.subs(theta, sp.pi/2)-N*N*(sp.Rational(1, 48)-1/(4*sp.pi**2)))

    # Independent full-crossing comparison, deliberately preserving residual.
    a, b = no_inversions(theta), no_inversions(sp.pi-theta)
    exchange_swap = a/3+(N*N/6-sp.Rational(1, 3))*b-sp.Rational(1, 6)+1/(2*N*N)
    exchange_identity = (-N*a/3+N*b/6+N/3-N*theta/(2*sp.pi)
                         +theta/(2*sp.pi*N)-1/(2*N)-1/(6*N**3))
    r = theta/sp.pi
    fusion_swap = N*N*r*r/4-r+sp.Rational(1, 2)+1/(2*N*N)
    fusion_identity = -N*r*r/4+N*r/2-N/6+(r/2-sp.Rational(2, 3))/N-1/(6*N**3)
    residual = N*N/36+N*N/(12*sp.pi**2)+sp.Rational(1, 6)
    zero(fusion_swap-exchange_swap-bulk_swap-residual)
    zero(fusion_identity-exchange_identity-bulk_identity+residual/N)
    print("Independent old trace exactly recovered; perpendicular untraced term is N^2*(1/48-1/(4*pi^2))*c/z^3.")
    print("Nonzero fusion comparison residual retained: (N^2/36+N^2/(12*pi^2)+1/6)*c/z^3.")


if __name__ == "__main__":
    gaussian_ordering()
    schwinger_changes()
    exact_moment_sum()
    perpendicular_integral()
    N = color_words()
    independent_scalar_checks()
    consistency_and_residual(N)
    print("Two individual ordered bulk graph integrals passed; remaining topologies have a separate replay.")
