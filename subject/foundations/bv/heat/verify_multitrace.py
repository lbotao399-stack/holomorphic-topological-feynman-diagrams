"""All traces at H=6. Exact plane constraints, solutions and exceptional Lie types."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, lcm
from random import Random

import sympy as sp
from flint import fmpz_mat

from verify_semisimple import pair, root_triples, roots


def partitions(degree, largest):
    if degree == 0:
        yield ()
    for i in range(min(largest, degree), 1, -1):
        for rest in partitions(degree - i, i):
            yield (i,) + rest


def multiply(a, b):
    values = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            values[i + j] += x * y
    return values


def polynomial_row(h, points, u, labels, traceless=False):
    """2 n (H+1)^2 lcm(binomial(H,j)) times the full plane test."""
    n = len(points)
    assert sum(x for x, y in points) == sum(y for x, y in points) == 0
    scale = lcm(*(comb(h, k) for k in range(h + 1)))
    signs = [(-1) ** k * (scale // comb(h, k)) for k in range(h + 1)]

    def contract(a, b):
        return sum(i * j * k for i, j, k in zip(a, reversed(b), signs, strict=True))

    # X = diag(x_i + t y_i) + u 1. Differentiate each trace before centering.
    powers = [[[1] for _ in points]]
    traces = [[n]]
    for _ in range(h + 1):
        powers.append([multiply(p, v) for p, v in zip(points, powers[-1], strict=True)])
        traces.append(list(map(sum, zip(*powers[-1], strict=True))))

    def monomial(label):
        out = [1]
        for degree in label:
            out = multiply(out, traces[degree])
        return out

    gradients = []
    for centre_degree, label in labels:
        assert centre_degree + sum(label) == h + 1
        g = [[0] * (h + 1) for _ in points]
        for j in set(label):
            k = label.index(j)
            base = monomial(label[:k] + label[k + 1 :])
            coefficient = j * label.count(j) * u**centre_degree
            for i, w in enumerate(powers[j - 1]):
                part = multiply(base, w) + [0] * centre_degree
                g[i] = [x + coefficient * y for x, y in zip(g[i], part, strict=True)]
        total = list(map(sum, zip(*g, strict=True)))
        central = [0] * (h + 1)
        if centre_degree and not traceless:
            central = [
                centre_degree * u ** (centre_degree - 1) * x for x in monomial(label)
            ]
            central += [0] * (centre_degree - 1)
        gradients.append(g + [total, central])

    answer = []
    for i, j in combinations_with_replacement(range(len(labels)), 2):
        dots = [contract(v, w) for v, w in zip(gradients[i], gradients[j], strict=True)]
        # Inverse trace metric on sl_n and 1/n on the centre.
        answer.append((n * sum(dots[:-2]) - dots[-2] + dots[-1]) * (1 + (i != j)))
    bare = sum(
        ((a[0] - c[0]) * (b[1] - c[1]) - (b[0] - c[0]) * (a[1] - c[1])) ** h
        for a, b, c in combinations(points, 3)
    )
    return answer + [bare * scale * n * 2 * (h + 1) ** 2]


def obstruction(n):
    h = 6
    max_centre = 0 if n == 4 else 1
    labels = [(i, t) for i in range(max_centre + 1) for t in partitions(h + 1 - i, n)]
    rng = Random(10643)
    # A finite list of necessary equations. No sampling argument for sufficiency.
    matrix = []
    for _ in range(50):
        pts = [(rng.randrange(-3, 4), rng.randrange(-3, 4)) for _ in range(n - 1)]
        pts.append(tuple(-sum(c) for c in zip(*pts, strict=True)))
        matrix.append(polynomial_row(h, pts, 0, labels, traceless=n == 4))
    reduced, _, rank = fmpz_mat(matrix).rref()
    assert rank == {4: 3, 5: 7, 6: 11, 7: 14, 8: 16, 9: 16}[n]
    variables = sp.symbols(f"a:{len(labels)}")
    monomials = [x * y for x, y in combinations_with_replacement(variables, 2)] + [1]
    relations = [
        sp.Poly(
            sum(int(reduced[k, j]) * m for j, m in enumerate(monomials)), *variables
        )
        .primitive()[1]
        .as_expr()
        for k in range(rank)
    ]
    assert sp.groebner(
        relations, *variables, order="grevlex", domain=sp.QQ
    ) == sp.groebner([1], *variables, order="grevlex", domain=sp.QQ)
    if n >= 8:
        assert relations[-1] == 1
    print(
        "sl" if n == 4 else "gl",
        n,
        "couplings",
        len(labels),
        "linear rank",
        rank,
        "unit ideal over Q",
        "linear" if relations[-1] == 1 else "quadratic equations",
    )


def simplex(degree, size):
    for ids in combinations_with_replacement(range(size), degree):
        yield tuple(ids.count(i) for i in range(size))


def rank_four():
    # Two independent signs in either row. Use the squared central coefficient.
    labels = [
        (0, (4, 3)),
        (0, (3, 2, 2)),
        (1, (2, 2, 2)),
        (3, (2, 2)),
        (5, (2,)),
        (7, ()),
    ]
    cases = [
        (Fraction(28, 3), -Fraction(91, 3), 307200),
        (Fraction(182, 3), -Fraction(343, 6), 537600),
    ]
    solutions = []
    for a, b, g2 in cases:
        coeff = [a, b, Fraction(7, 64), Fraction(7, 16), Fraction(21, 20), Fraction(1)]
        solutions.append(
            [
                (
                    coeff[i] * coeff[j] * (g2 if i >= 2 else 1)
                    if (i < 2) == (j < 2)
                    else 0
                )
                for i, j in combinations_with_replacement(range(len(coeff)), 2)
            ]
            + [1]
        )
    count = 0
    for x, y in product(simplex(6, 4), simplex(6, 3)):
        points = list(zip(x[:-1], y, strict=True)) + [(-sum(x[:-1]), -sum(y))]
        values = polynomial_row(6, points, x[-1], labels)
        # Check the mixed part too, before using the central reflection.
        assert all(
            values[j] == 0
            for j, (l, r) in enumerate(combinations_with_replacement(range(6), 2))
            if l < 2 <= r
        )
        for v in solutions:
            assert sum(a * b for a, b in zip(values, v, strict=True)) == 0
        count += 1
    assert count == 2352
    print("gl 4 full interpolation", count, "both branches and sign changes; all zero")


def rank_three():
    # Direct polynomial test on a coroot basis. Its span is the full Cartan.
    for m in range(1, 17):
        h = 2 * m
        c2 = (
            4
            * Fraction(3, 4) ** m
            * (2 * m + 1) ** 2
            * Fraction(comb(2 * m, m - 1), m + 2)
        )
        term, bare = polynomial_row(
            h, [(1, 0), (-1, 1), (0, -1)], 0, [(0, (3,) + (2,) * (m - 1))]
        )
        assert term * c2 + bare == 0 and bare > 0
        if h == 6:
            assert c2 == Fraction(63, 4) ** 2
    print("sl 3 coroot plane H=2..32 even, all zero; H=6 c^2=3969/16")


def exceptional():
    # D5-invariant septics: the Pfaffian times p2 or z^2, plus z times
    # an even invariant of the first five coordinates and z.
    coords = sp.symbols("x1:6") + (sp.Symbol("z"),)

    def basis(v):
        x, z = v[:-1], v[-1]
        pf = sp.prod(x)
        a, b, c = (sum(t**j for t in x) for j in (2, 4, 6))
        return sp.Matrix(
            [
                pf * a,
                pf * z**2,
                z * c,
                z * b * a,
                z * a**3,
                z**3 * b,
                z**3 * a**2,
                z**5 * a,
                z**7,
            ]
        )

    shift = pair(coords, (1,) * 6) / 4
    original = basis(coords)
    diff = original - basis([v - shift for v in coords])
    letters = sp.symbols("g:9")
    eq = sp.Poly(diff.dot(sp.Matrix(letters)), *coords).coeffs()
    matrix = sp.linear_eq_to_matrix(eq, letters)[0]
    co = sp.Matrix([-8, -24, 0, -2, 1, -6, 1, -3, 9])
    assert matrix.rank() == 8 and matrix * co == sp.zeros(matrix.rows, 1)
    data = roots(True)
    triples = list(root_triples(data, dict.fromkeys(data, 2)))
    x = (1, 0, 0, 0, 0, 0)
    for k, expected in ((1, Fraction(51, 4)), (2, Fraction(627, 4))):
        y = (0,) + (1,) * k + (0,) * (5 - k)
        bare = sum(
            weight * Fraction(pair(a, x) * pair(b, y) - pair(a, y) * pair(b, x), 4) ** 6
            for (a, b, _), weight in triples
        )
        assert bare == expected
        t = sp.Symbol("t")
        values = dict(
            zip(coords, [a + t * b for a, b in zip(x, y, strict=True)], strict=True)
        )
        grad = [
            sp.Poly(sp.diff(original.dot(co), i).xreplace(values), t) for i in coords
        ]
        assert all(p.is_zero for p in grad[:-1])
        tree = (
            sum(
                (-1) ** j * grad[-1].nth(j) * grad[-1].nth(6 - j) / comb(6, j)
                for j in range(7)
            )
            / 3
        )
        assert tree == sp.Rational(32, 45)
        print("E6 spin reflection rank 8, k", k, "bare", bare, "tree norm", tree)


def stable():
    # Independently collect the weighted sum eliminating every trace coefficient.
    for h in range(4, 102, 2):

        def key(j, h=h):
            return (j, 1) if j < h // 2 else (h - 1 - j, -1)

        total = {}
        constant = 0
        for r in range(1, h - 1):
            for s in range(1, h - r):
                t = h - r - s
                # Coefficient 1 for every ordered triple, minus 3/2 per (1,s,h-1-s)
                weight = 2 - 3 * (r == 1)
                constant += weight
                for i, j in [(r, s), (r, t), (s, t)]:
                    a, u = key(i)
                    b, v = key(j)
                    index = tuple(sorted((a, b)))
                    total[index] = total.get(index, 0) + u * v * weight
        # The unweighted quadratic sum is -3/2 sum(w_s^2);
        # subtract three copies of the r=1 equations after doubling.
        assert not any(total.values()) and constant == (h - 2) * (h - 4)
    print(
        "stable certificate H=4..100 even, quadratic terms vanish, doubled residual (H-2)(H-4)"
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    rank_three()
    rank_four()
    for rank in range(4, 10):
        obstruction(rank)
    exceptional()
    stable()
