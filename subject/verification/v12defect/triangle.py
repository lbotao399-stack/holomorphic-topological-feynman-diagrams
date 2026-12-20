"""CP (7.3.1–4). Exact ordered hCS integral and quadratic-current Ward test."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial


def sign(sequence):
    if len(set(sequence)) < len(sequence):
        return 0
    return (-1) ** sum(x > y for i, x in enumerate(sequence) for y in sequence[i + 1 :])


def eps(i, j, k):
    return sign([i, j, k])


def orientation(before, after):
    assert set(before) == set(after)
    return sign([after.index(x) for x in before])


def wedge(edges):
    """Return the top coefficient of the product of the iota forms.

    Each edge component is an integer linear combination of node coordinates.
    A coordinate with index >= 2 times the number of edges is held fixed.
    """
    expand = []
    for edge in edges:
        terms = []
        for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
            for (m, a), (n, b), (p, c) in product(
                edge[i].items(), edge[j].items(), edge[k].items()
            ):
                if max(n, p) < 2 * len(edges):
                    terms.append((m, n, p, a * b * c))
        expand.append(terms)
    top = Counter()
    for terms in product(*expand):
        order = [t for _, n, p, _ in terms for t in (n, p)]
        coeff = sign(order)
        for _, _, _, s in terms:
            coeff *= s
        top[tuple(sorted(m for m, _, _, _ in terms))] += coeff
    return {k: v for k, v in top.items() if v}


def propagator():
    # sigma3 = (-1)^3 (-2 i)^3. Represent multiples of i by their real coefficient.
    sigma = (-1) ** 3 * (-2) ** 3 * (-1)
    assert sigma == -8
    for mu, nu, lam, q in product(range(3), repeat=4):
        lhs = sum(eps(mu, nu, r) * eps(r, lam, q) for r in range(3))
        assert lhs == (mu == lam) * (nu == q) - (mu == q) * (nu == lam)
        # Coefficient of dbar U_mu dbar X_lam in iota_{X-U}, stripping bar E_q.
        if mu == nu:
            assert -eps(q, mu, lam) == -eps(mu, lam, q)
    print("7  sigma3 = -8i. Curl inverse = identity minus longitudinal projector.")
    return sigma


def transverse():
    # Coordinates ordered x,u1,u2,y,v1,v2,z. The end points are 0,z.
    left = [{j: 1} for j in range(3)]
    middle = [{j: -1, j + 3: 1} for j in range(3)]
    right = [{6: 1, 3: -1}, {4: -1}, {5: -1}]
    numerator = wedge([left, middle, right])
    assert numerator == {(1, 5, 6): 1, (2, 4, 6): -1}
    # Collapse the interior line. The two tangential differences are independent
    # one-forms, but the remaining two normal contractions are collinear.
    assert wedge([left, [{3: 1}, {1: -1}, {2: -1}]]) == {}
    # adjugate entries as linear forms in the three Schwinger rates.
    adj = (((0, 1, 1), (0, 1, 0)), ((0, 1, 0), (1, 1, 0)))
    moments = {}
    for i, j in product((1, 2), repeat=2):
        wick = Counter()
        for (m, n, _), s in numerator.items():
            for r, t in permutations((0, 1)):
                if (i, j) != ((m, n)[r] % 3, (m, n)[t] % 3):
                    continue
                for k, l in product(range(3), repeat=2):
                    wick[tuple(sorted((k, l)))] += s * adj[0][r][k] * adj[1][t][l]
        moments[i, j] = {k: v for k, v in wick.items() if v}
        assert moments[i, j] == {
            (r, t): sign((i, j)) for r in range(3) for t in range(r + 1, 3) if i != j
        }
    print("7  Numerator = zbar (u1bar v2bar - u2bar v1bar). Middle contact = 0.")
    # Completing the longitudinal square. Let a,b,c be independent.
    # Check L^-1 numerators for the saddle and the energy c-c^2(a+b)/L.
    for a, b, c in product((1, 2, 3), repeat=3):
        det = a * b + a * c + b * c
        x, y = b * c, (a + b) * c
        assert (a + b) * x - b * y == 0
        assert (b + c) * y - b * x == c * det
        assert c * (det - y) == a * b * c
    print("7  Four Wick moments = epsilon_ij/(ab+ac+bc).")
    return moments[1, 2][0, 1]


def simplex(p, q, r):
    return Fraction(
        factorial(p) * factorial(q) * factorial(r), factorial(p + q + r + 2)
    )


def ordered_kernel(sigma, moment):
    # (abc)^2 d^3a / L^4 becomes T^-4 d^3t. The radial Gamma integral is 1.
    volume = simplex(0, 0, 0)
    powers = simplex(1, 0, 0), simplex(0, 1, 0), simplex(0, 0, 1)
    assert sum(powers) == volume
    # Mean of x between endpoints z1 and z2 against the same simplex.
    assert (volume - powers[0], powers[0]) == (Fraction(1, 3), Fraction(1, 6))
    # Independent two-step Feynman parameter reduction of the moment x^0 u2 v1.
    # The final integral has weights t^2, t(1-t) for z1, z2.
    beta = Fraction(1, 3), Fraction(1, 2) - Fraction(1, 3)
    assert beta == (volume - powers[0], powers[0])
    block_sign = orientation("ABCDEFabcdef", "ABCabcDEFdef")
    kernel = Fraction(block_sign * (-8), sigma) * moment * volume
    assert kernel == Fraction(-1, 2)
    print("7  Reciprocal-time simplex = 1/2. Tangential moment weights = 1/3, 1/6.")
    print(f"7  Ordered kernel times (2 pi i)^3 z, jets 12 = {kernel}.")
    return kernel


def ward(kernel):
    # H, I, ABC, DEF are holomorphic volume letters for U,V,X,Y.
    # Lowercase u,v are antiholomorphic end points. The X,Y vertices are
    # labelled by (external, internal, spoke) = (a,b,c), (d,e,f).
    vertex_sign = orientation("HIABCDEFucbefvad", "HuIvABCabcDEFdef")
    assert vertex_sign == -1
    # Labelled Wick contractions. One external and two ordered edge slots per
    # cubic, and a bijection of spokes with the two endpoints.
    slots = tuple(permutations(range(3)))
    wick = sum(
        sign(x) ** 2 * sign(y) ** 2
        for x, y, _ in product(slots, slots, permutations(range(2)))
    )
    pair_weight = Fraction(wick, factorial(3) ** 2 * factorial(2) ** 2)
    # Reorder dbar s next to ds. Clockwise boundary contributes another minus.
    contour = -orientation("HIABCDEFabcdefu", "HuIABCDEFabcdef")
    assert contour == 1
    # Coefficient of A_1 chi_2. epsilon_21 from chi_X A_Y, -epsilon_12
    # from -A_X chi_Y. Retain the two-current part symmetrically.
    external = sign((2, 1)) - sign((1, 2))
    anomaly = vertex_sign * pair_weight * contour * kernel * external
    # For v-u, dbar_u has negative residue and dbar_v positive residue.
    defect = Fraction(-sign((2, 1)) + sign((1, 2)), 2)
    assert anomaly == Fraction(-1, 2) and defect == 1
    print(f"7  Graph anomaly in d^2/[ell (2 pi i)^2] = {anomaly}.")
    print(f"7  Required pole in 1/[ell (2 pi i)^3] = {-anomaly / defect}.")
    print(
        "7  Conditional on cubic action and Wick weight. (7.3.3) lacks the second jet."
    )


if __name__ == "__main__":
    ward(ordered_kernel(propagator(), transverse()))
