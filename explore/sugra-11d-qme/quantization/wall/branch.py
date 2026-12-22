"""Arithmetic checks of the lower E8 wall and the comparison of filtrations."""

from itertools import permutations, product
from math import factorial, prod

from sympy import I, Rational as Q, expand, pi, simplify, symbols


def orientations():
    def sign(perm):
        return (-1) ** sum(i > j for a, i in enumerate(perm) for j in perm[a + 1 :])

    # A_i^j = p_j(v_i). Two independent choices per row after conservation.
    def basis(i, j):
        others = [x for x in range(4) if x != i]
        return tuple(int(k == others[j]) - int(k == others[2]) for k in range(4))

    terms = 0
    for row in product(range(2), repeat=4):
        x = [basis(i, j) for i, j in enumerate(row)]
        total = 0
        for order in permutations(range(4)):
            a, b, c, d = order
            value = x[a][b] * x[c][d] * x[b][d] * x[d][b]
            terms += bool(value)
            total += sign(order) * value
        assert total == 0
    assert terms > 0
    print("vector wall quartic, 16 polarizations, nonzero summands cancelling", terms)

    # The two possibilities for the common exterior orientation of a transgression.
    for sigma in permutations(range(6)):
        first = sigma[0]
        det = (-1) ** (5 - first) * sign(sigma[1:])
        assert sign(sigma) * det == -1
    print("cyclic transgression coefficients in first-five determinant", -factorial(6))


def loops():
    # Decorate each hexagon vertex by bulk (1) or wall (0).
    surviving = []
    for x in product((0, 1), repeat=6):
        real_edges = sum(a or b for a, b in zip(x, x[1:] + x[:1]))
        if real_edges == sum(x):
            surviving.append(sum(x))
    assert surviving == [0, 6]
    print("hexagon bulk vertex counts", surviving)

    a, p, u, v = symbols("a p u v")
    traces = {2: p, 4: u, 6: v}
    cycles = {2: -Q(1, 12), 4: Q(1, 720), 6: -Q(1, 30240)}

    def moment(j):
        def cycle_factors(perm):
            seen = set()
            for start in perm:
                if start in seen:
                    continue
                i, size = start, 0
                while i not in seen:
                    size += 1
                    seen.add(i)
                    i = perm[i]
                yield cycles.get(size, 0) * traces.get(size, 0)

        return sum(prod(cycle_factors(perm)) for perm in permutations(range(j)))

    scalar = {j: moment(j) for j in (0, 2, 4, 6)}
    adjoint = {0: 248, 2: 60 * a, 4: 36 * a**2, 6: 30 * a**3}
    tangent = {0: 4, **traces}
    wheel = 0
    for j in scalar:
        count = factorial(6) // (factorial(j) * factorial(6 - j))
        wheel += count * scalar[6 - j] * (adjoint[j] + tangent[j]) / 2
    L = a - p / 2
    c4 = (p**2 - 2 * u) / 8
    assert expand(wheel - 15 * (L**3 - L * c4)) == 0
    g, t = symbols("g t", nonzero=True)
    hbar = -8 * g * t**3 * (2 * pi * I) ** 5
    lam = -g * t**2 / 6
    tree = -factorial(6) * (g * t**3 / 6 * L**3 + lam * t * L * c4)
    assert expand(tree - hbar * wheel / (2 * pi * I) ** 5) == 0
    assert simplify(lam**3 / (g * hbar**2)) == 1 / (14155776 * pi**10)
    print("full wheel + transgression", 0, "calibration", simplify(lam**3 / (g * hbar**2)))


def filtrations():
    def order(m, w):
        assert (m + w) % 2 == 1
        return (m + w - 1) // 2

    for m in range(1, 9):
        terms = []
        for w in range((m + 1) % 2, m + 4, 2):
            n = order(m, w)
            h = m + 3 - w
            d = 5 * n + h - w
            P = 2 * d - 2 * (h + w) - w - 10
            assert P == 5 * (m - 3)
            if n < 2:
                continue
            for j in range(6):
                weight = (P + 2 * (h + 5) + w) // 2 + 4 * (h + j) + 2 * w + j
                assert weight == 5 * (n + h + j) > 5 + 4 * (h + j)
            if n <= 6:
                terms.append(w)
            if m in (5, 6) and n > 5:
                assert m + 9 - w <= 8
        print("power", m, "auxiliary form counts, 2 <= n <= 6", terms)
    # Order m=8, all potential numbers in the polynomial criterion.
    for w in (1, 3, 5, 7, 9, 11):
        n = order(8, w)
        assert n == 4 + (w - 1) // 2
        assert (17 - w <= 8) == (n > 7)
        for j in (1, 3, 5, 7):
            assert min(j, 8 - j) <= 3
        # In the two-loop graph the heat operation itself has order two.
        for wj in (1, 3, 5):
            for r in range(12):
                # Eleven cubics, r of them YFF, and a single curvature quintic.
                if w == 11 + 2 * r + wj - 13:
                    assert n == 2 + r + order(2, wj)
        print("fourth defect w, n, ordinary vector degree", w, n, 17 - w)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions.")
    orientations()
    loops()
    filtrations()
