"""Two independent integrals for the three-line cubic graph of 4d CS theory."""
from fractions import Fraction as F
from itertools import permutations, product
from math import ceil, floor

from flint import arb, arb_series, ctx, fmpq


def det(u, v):
    return u[0]*v[1]-u[1]*v[0]


def dot(u, v):
    return u[0]*v[0]+u[1]*v[1]


def ball(value):
    value = F(value)
    return arb(fmpq(value.numerator, value.denominator))


def grid(bits):
    """Dyadic intervals partitioning [0,1], with outward-rounded radii."""
    return [arb((2*i+1, -bits-1), (1, -bits-1)) for i in range(1 << bits)]


def ordering(first, second, displacement, cells):
    """Probability that the first endpoint precedes the second."""
    if not displacement:
        return ball(F(1, 2))
    a, b, delta = map(ball, (first**2, second**2, displacement))
    def integrand(s):
        product = s*(1-s)
        denominator = s**2+(1-s)**2
        u = s**2/denominator
        v = (product/denominator)**2
        variance = a*u+b*(1-u)
        shifted = variance+v*delta**2
        # u=s^2/(s^2+(1-s)^2) removes both endpoint square roots.
        measure = 2*product**2/denominator**3
        return measure*(3*variance+2*v*delta**2)/(variance**2*shifted*shifted.sqrt())

    count = len(cells)
    total = arb(0)
    for s in cells:
        second_order = integrand(arb_series([s, 1], prec=3))[2]
        total += integrand(s.mid()) + second_order/(12*count**2)
    return (1+a*b*delta*total/(2*len(cells)))/2


def residue_integral(tangents, offsets, spectral, bits):
    normals = [(-y, x) for x, y in tangents]
    scalar = arb(0)
    probabilities = []
    cells = grid(bits)
    for i in range(3):
        j, k = (i+1)%3, (i+2)%3
        projections = [dot(normals[m], tangents[i]) for m in (j, k)]
        first, second = [abs((spectral[i]-spectral[m])/projection)
                         for m, projection in zip((j, k), projections)]
        intersections = [(offsets[m]-offsets[i]*dot(normals[m], normals[i]))/projection
                         for m, projection in zip((j, k), projections)]
        p = ordering(first, second, intersections[1]-intersections[0], cells)
        probabilities.append(p)
        sign = 1 if projections[0]*projections[1] > 0 else -1
        scalar -= sign*(p-ball(F(1, 2))) / ball((spectral[i]-spectral[j])*(spectral[i]-spectral[k]))
    return scalar, probabilities


def schwinger_integral(tangents, offsets, spectral, bits):
    """Direct positive-scale Gaussian integration followed by six simplex sectors.

    The numerical witness uses real spectral coordinates. No ordering
    probability or residue enters this calculation.
    """
    minors = [[det(left, right) for right in tangents] for left in tangents]
    separation = sum(offsets[i]*minors[(i+1)%3][(i+2)%3] for i in range(3))
    c = ball(separation)
    total = arb(0)
    cells = grid(bits)
    for i, j, k in permutations(range(3)):
        m, n, l = (ball(minors[a][b]**2) for a, b in ((i, j), (i, k), (j, k)))
        ij, ik, jk = (ball(spectral[a]-spectral[b]) for a, b in ((i, j), (i, k), (j, k)))
        def integrand(x, s):
            y = s**2
            # The three Schwinger parameters have ratios 1 : x : xy.
            scale = 1+x*(1+y)
            gram = m+y*n+x*y*l
            variance = ij**2+y*ik**2+x*y*jk**2
            quad = gram*variance+c**2*y*scale
            hi, hj, hk = -ij-y*ik, ij-x*y*jk, ik+x*jk
            numerator = m*hi*hj+y*n*hi*hk+y*l*hj*hk
            return y*gram*numerator/(scale.sqrt()*quad**2*quad.sqrt())

        for x in cells:
            x_series = arb_series([x, 1], prec=3)
            for s in cells:
                s_series = arb_series([s, 1], prec=3)
                # Apply the 1d midpoint remainder in x at fixed s, then
                # in s at the midpoint of x. Each series gives f''/2.
                second_order = integrand(x_series, s)[2]+integrand(x.mid(), s_series)[2]
                total += integrand(x.mid(), s.mid()) + second_order/(12*len(cells)**2)
    return 3*c*total/(4*len(cells)**2)


def rational_interval(value, scale):
    if not value.is_finite():
        raise ArithmeticError("nonfinite enclosure")
    return (floor(F(str(value.lower().fmpq()))*scale),
            ceil(F(str(value.upper().fmpq()))*scale))


def check_colors():
    # In the defining representation c_ij is the swap minus 1/N. The
    # scalar terms cancel in each commutator. Evaluate the cubic color
    # separately using tr([E_ab,E_cd] E_ef) and three dual matrix units.
    def swap(state, i, j):
        moved = list(state)
        moved[i], moved[j] = moved[j], moved[i]
        return tuple(moved)

    for n in (2, 3, 4):
        nonzero = 0
        for state in product(range(n), repeat=3):
            for target in product(range(n), repeat=3):
                # E_{target,state} is the only matrix unit taking each
                # source to its requested target. Its trace-dual reverses it.
                p, q, r = state
                a, b, c = target
                color = int(a == q and b == r and c == p)-int(b == p and a == r and c == q)
                nonzero += bool(color)
                for i in range(3):
                    j, k = (i+1)%3, (i+2)%3
                    first = swap(swap(state, i, k), i, j)
                    second = swap(swap(state, i, j), i, k)
                    assert int(first == target)-int(second == target) == color
        assert nonzero == 2*(n**3-n)
    print("All three cyclic commutators equal the cubic trace color at ranks 2, 3 and 4.")


def check():
    ctx.prec = 96
    tangents = [(F(1), F(0)), (F(0), F(1)), (F(3, 5), F(4, 5))]
    offsets = list(map(F, (0, 0, 1)))
    spectral = list(map(F, (0, 1, 2)))
    value, probabilities = residue_integral(tangents, offsets, spectral, 8)
    direct = schwinger_integral(tangents, offsets, spectral, 6)
    for result in (value, direct):
        assert ball(-F(76, 1000)) < result < ball(-F(75, 1000))
    assert value.overlaps(direct)
    print("Cubic by spectral residues, endpoints rounded outwards at 10^-6:",
          rational_interval(value, 10**6))
    print("Cubic by four-dimensional Schwinger integration, same units:",
          rational_interval(direct, 10**6))
    print("Three ordering probabilities, same units:",
          [rational_interval(p, 10**6) for p in probabilities])
    zero, _ = residue_integral(tangents, [F(0)]*3, spectral, 4)
    assert zero.is_zero()
    # Reversing one line flips its tangent and signed offset together.
    flipped = [tangents[0], tangents[1], tuple(-v for v in tangents[2])]
    reverse, _ = residue_integral(flipped, [0, 0, -1], spectral, 7)
    assert reverse > 0 and reverse.overlaps(-value)
    check_colors()


if __name__ == "__main__":
    check()
