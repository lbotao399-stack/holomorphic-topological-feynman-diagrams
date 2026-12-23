"""Rational checks for the absolute puncture and positive-jet comparisons."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product


def accumulate(poly, monomial, value):
    if value:
        poly[monomial] = poly.get(monomial, 0) + value
        if not poly[monomial]:
            del poly[monomial]


def linear(*terms):
    output = {}
    for scale, poly in terms:
        for key, value in poly.items():
            accumulate(output, key, scale * value)
    return output


def sign(seq):
    if len(set(seq)) != len(seq):
        return 0
    return (-1) ** sum(a > b for a, b in combinations(seq, 2))


def rank(columns):
    pivots = {}
    for column in columns:
        col = column.copy()
        while col:
            lead = min(col)
            if lead in pivots:
                col = linear((1, col), (-col[lead], pivots[lead]))
            else:
                pivots[lead] = linear((Q(1, col[lead]), col))
                break
    return len(pivots)


def closed_linear_forms():
    # Spatial exterior derivative of each quadratic monomial times dz_k.
    for i, j in combinations_with_replacement(range(5), 2):
        for k in range(5):
            col = {}
            for t, l in ((i, j), (j, i)):
                accumulate(col, (t, *sorted((l, k))), sign((l, k)))
            yield col


def cross_with_plane(col):
    output = {}
    for (t, i, j), value in col.items():
        for k in range(5):
            accumulate(output, (k, t), value * sign((k, 0, 1, i, j)))
    assert sum(output.get((i, i), 0) for i in range(5)) == 0
    assert all(i >= 2 for i, t in output)
    return output


def images(order):
    # Divergence-free vectors V=(d_j h) d_i - (d_i h) d_j.
    for i, j in combinations(range(5), 2):
        for h in combinations_with_replacement(range(5), order + 1):
            vector = {}
            form = {}
            for a, b, s in ((i, j, 1), (j, i, -1)):
                for r, term in enumerate(h):
                    if term != b:
                        continue
                    jet = h[:r] + h[r + 1 :]
                    accumulate(vector, (a, *jet), s)
                    if a < 2:
                        l = 1 - a
                        for u, t in enumerate(jet):
                            key = jet[:u] + jet[u + 1 :] + tuple(sorted((t, l)))
                            accumulate(form, key, s * (1 - 2 * a) * sign((t, l)))
            yield vector, form


def slots():
    linear_forms = list(closed_linear_forms())
    linear_vectors, orbit = zip(*images(1))
    quadratic_vectors, kernel = zip(*images(2))
    assert all(not cross_with_plane(f) for f in kernel)
    assert rank(linear_forms) == 40 and rank(map(cross_with_plane, linear_forms)) == 14
    assert rank(linear_vectors) == 24 and rank(orbit) == 7
    assert rank(quadratic_vectors) == 70 and rank(kernel) == 26
    print("linear X 24, tangent 7, normal image 14, planar 3")
    print("quadratic X 70, image 26, linear F 40, image 14")


def wedge(a, b):
    out = {}
    for i, x in a.items():
        for j, y in b.items():
            seq = i + j
            accumulate(out, tuple(sorted(seq)), sign(seq) * x * y)
    return out


def matrix(rows, cols, f):
    return [[f(i, j) for j in range(cols)] for i in range(rows)]


def matmul(a, b):
    return matrix(
        len(a),
        len(b[0]),
        lambda i, j: linear(*((1, wedge(a[i][k], b[k][j])) for k in range(len(b)))),
    )


def traceless(a):
    mean = linear(*((Q(1, len(a)), a[i][i]) for i in range(len(a))))
    return matrix(
        len(a),
        len(a),
        lambda i, j: linear((1, a[i][j]), (-(i == j), mean)),
    )


def curvature():
    theta = matrix(5, 5, lambda i, j: {(5 * i + j,): 1})
    theta[4][4] = linear(*((-1, theta[i][i]) for i in range(4)))
    square = matmul(theta, theta)

    def deriv(p):
        result = {}
        for seq, coeff in p.items():
            for index, t in enumerate(seq):
                i, j = divmod(t, 5)
                for pair, value in square[i][j].items():
                    total = seq[:index] + pair + seq[index + 1 :]
                    accumulate(
                        result,
                        tuple(sorted(total)),
                        -((-1) ** index) * coeff * value * sign(total),
                    )
        return result

    assert not any(deriv(p) for row in square for p in row)
    normal = [row[2:] for row in theta[2:]]
    cross = matmul([row[:2] for row in theta[2:]], [row[2:] for row in theta[:2]])
    a = [[linear((-1, p)) for p in row] for row in traceless(normal)]
    c = traceless(cross)
    aa, ac, ca = matmul(a, a), matmul(a, c), matmul(c, a)
    assert not linear(*((1, c[i][i]) for i in range(3)))
    upper = {5 * i + j for i in range(2) for j in range(2, 5)}
    for i, j in product(range(3), repeat=2):
        assert deriv(a[i][j]) == linear((1, aa[i][j]), (1, c[i][j]))
        assert deriv(c[i][j]) == linear((1, ac[i][j]), (-1, ca[i][j]))
        assert all(len(set(term) & upper) == 1 for term in c[i][j])
    print("Maurer-Cartan 24 generators, normal curvature and Bianchi 9+9 entries")


def shifts():
    letters = [(j + 2, 2 * j - 1, Q(5 * (j - 1), 2)) for j in range(5)]
    letters.extend([(6, 1, -Q(5, 6)), (1, 1, 0), (6, 1, Q(5, 6))])
    assert sum(n * max(0, h - p) for n, h, p in letters) == 21
    assert sum(n * max(0, 15 * h - 14 * p) for n, h, p in letters) == 345
    assert max(2 * a + 3 * b for a in range(7) for b in range(7 - a)) == 18
    for t in range(3, 101):
        largest = None
        for s, a, j in product(range(7), range(7), range(3)):
            r = 2 * t + 2 - j + Q(s - a, 3)
            assert Q(5, 2) * (r - 2 + j) + Q(5, 6) * (a - s) == 5 * t
            diff = 2 * r - 2 + j + a - 5 * t
            assert diff == -t + 2 - j + Q(2 * s + a, 3)
            largest = max(largest, diff) if largest is not None else diff
        assert largest == 8 - t
    print("bounds d <= 21, P + 15d <= 345, 3T <= 18 on restriction")
    print("fixed length d-m <= 8-T, 14406 checks, T=3 through 100")


def cech():
    count = 0
    for size in range(1, 11):
        for sub in combinations(range(1, 11), size):
            exponent = size * (size + 1) // 2 + sum(sub)
            for pos, i in enumerate(sub):
                old = exponent - size - i
                assert (-1) ** (old + pos) + (-1) ** (
                    exponent + size + i - 1 - pos
                ) == 0
                count += 1
    assert count == 5120
    print("Cech cancellations", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Checks require assertions")
    slots()
    curvature()
    shifts()
    cech()
