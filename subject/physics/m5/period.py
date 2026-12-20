"""Exact finite checks of the two period charts and all nonnegative Miura modes."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import comb, factorial, gcd, prod


def rising(x, degree):
    return prod(x + j for j in range(degree))


def determinant(matrix):
    result = F(1)
    for j, row in enumerate(matrix):
        if not row[j]:
            k = next(k for k in range(j + 1, len(matrix)) if matrix[k][j])
            matrix[j], matrix[k] = matrix[k], row
            row = matrix[j]
            result = -result
        result *= row[j]
        for k in range(j + 1, len(matrix)):
            scale = matrix[k][j] / row[j]
            matrix[k] = [a - scale * b for a, b in zip(matrix[k], row)]
    return result


def jacobian(s, derivatives):
    total = sum(s)
    return determinant(
        [
            [(deriv[i] * total - s[i] * sum(deriv)) / total**2 for deriv in derivatives]
            for i in range(len(s) - 1)
        ]
    )


def orientations():
    top = sectors = 0
    for n in range(1, 7):
        u = [F(j + 1, j + 2) for j in range(n - 1)]
        for k in range(n):
            s = u[:k] + [F(1)] + u[k:]
            derivatives = [[F(i == j) for i in range(n)] for j in range(n) if j != k]
            assert jacobian(s, derivatives) == (-1) ** (n - 1 - k) / sum(s) ** n
            top += 1
        for sigma in permutations(range(n)):
            signs = prod(
                -1 if i > j else 1 for r, i in enumerate(sigma) for j in sigma[r + 1 :]
            )
            s = [F(0)] * n
            derivatives = [[F(0)] * n for _ in u]
            for r, i in enumerate(sigma):
                s[i] = prod(u[:r])
                for j in range(r):
                    derivatives[j][i] = s[i] / u[j]
            jac = prod(v ** (n - 2 - j) for j, v in enumerate(u))
            assert (
                jacobian(s, derivatives) == signs * (-1) ** (n - 1) * jac / sum(s) ** n
            )
            sectors += 1
    print("oriented top faces", top, "permutation sectors", sectors)


def indices(size, weight):
    if size == 1:
        yield (weight,)
    else:
        for i in range(weight + 1):
            for tail in indices(size - 1, weight - i):
                yield (i,) + tail


def moment(a, theta):
    """Moment of partial sums r_i=t_i+...+t_n, with no partial denominators."""
    degree = 0
    numerator = 1
    for j in reversed(range(1, len(a))):
        numerator *= rising((len(a) - j) * theta + degree, a[j])
        degree += a[j]
    return F(numerator) / rising(len(a) * theta, degree)


def multiply_by_power(poly, j, mode):
    for a, coeff in poly.items():
        yield a[:j] + (a[j] + mode,) + a[j + 1 :], coeff


def direct_moment(a, theta):
    n = len(a)
    poly = {(0,) * n: 1}
    for i, power in enumerate(a):
        for _ in range(power):
            new = defaultdict(int)
            for j in range(i, n):
                for exp, coeff in multiply_by_power(poly, j, 1):
                    new[exp] += coeff
            poly = new
    numerator = sum(
        coeff * prod(rising(theta, p) for p in exp) for exp, coeff in poly.items()
    )
    return F(numerator) / rising(n * theta, sum(a))


def screened(N, level, theta, c, kappa):
    n = N - 1
    moments = {}
    for degree in range(level + 1):
        for a in indices(n, degree):
            moments[a] = moment(a, theta)
            assert moments[a] == direct_moment(a, theta)
    state = {}

    def append(mon, degree, poly):
        if degree == level:
            coefficient = sum(moments[a] * coeff for a, coeff in poly.items())
            if coefficient:
                state[mon] = coefficient
            return
        for i in range(N):
            for r in range(1, level + 1 - degree):
                key = (i, r)
                if mon and key < mon[-1]:
                    continue
                factor = c / (kappa * r * (mon.count(key) + 1))
                new = defaultdict(F)
                for j, sign in ((i, 1), (i - 1, -1)):
                    if 0 <= j < n:
                        for a, coeff in multiply_by_power(poly, j, r):
                            new[a] += coeff * sign * factor
                append(mon + (key,), degree + r, new)

    append((), 0, {(0,) * n: F(1)})
    assert kappa * level * state[((0, level),)] == c
    return state, len(moments)


def eigenvalues(p, d):
    N = len(p)
    values = [
        prod(q + d * (k + j + 1 - N) for j, q in enumerate(p)) for k in range(N + 1)
    ]
    # Newton expansion of the indicial polynomial in falling factorials.
    return [
        sum((-1) ** (r - k) * comb(r, k) * values[k] for k in range(r + 1))
        / (factorial(r) * d**r)
        for r in reversed(range(N + 1))
    ]


def action(state, level, output, kappa, d):
    # Distinct sheets occur once. Later annihilators cannot remove a processed sheet.
    current = {(0, m): v for m, v in state.items()}
    for i in reversed(range(len(output))):
        new = defaultdict(F)
        for (spin, mon), coeff in current.items():
            if not coeff:
                continue
            power = sum(r for _, r in mon) - level - spin
            new[spin, mon] += coeff
            new[spin + 1, mon] += (power * d + output[i]) * coeff
            for key, mult in Counter(mon).items():
                if key[0] == i:
                    pos = mon.index(key)
                    nxt = mon[:pos] + mon[pos + 1 :]
                    new[spin + 1, nxt] += mult * key[1] * kappa * coeff
            used = sum(r for j, r in mon if j >= i)
            for r in range(1, level - used + 1):
                nxt = tuple(sorted(mon + ((i, r),)))
                new[spin + 1, nxt] += coeff
        current = new
    return {
        key: coeff
        for key, coeff in current.items()
        if coeff and sum(r for _, r in key[1]) <= level
    }


def check(N, level, theta=None):
    target = theta is None
    if target:
        theta = F(1 - level, N)
    c = F(3, 2)
    kappa = c**2 / (1 - theta)
    d = c - kappa / c
    shift = kappa * (1 - level - N * theta) / c
    output = [shift * (int(i == 0) - F(1, N)) for i in range(N)]
    p = output.copy()
    p[0] -= c
    p[-1] += c
    state, count = screened(N, level, theta, c, kappa)
    expected = {
        (s, m): eig * v
        for s, eig in enumerate(eigenvalues(p, d))
        if eig
        for m, v in state.items()
    }
    actual = action(state, level, output, kappa, d)
    assert actual == expected
    assert action(state, level, output, kappa, -d) != expected
    if target:
        grouped = [j for j in range(2, N - 1) if (j * theta).denominator == 1]
        assert bool(grouped) == (gcd(N, level - 1) != 1)
        for j in grouped:
            h = int(-j * theta)
            assert all(theta + r for r in range(h + 1))
            assert j * theta + h == 0
        contour = ("bare only " + str(grouped)) if grouped else "distinct"
    else:
        contour = "shifted input"
    print(
        "N",
        N,
        "level",
        level,
        "theta",
        theta,
        "moments",
        count,
        "monomials",
        len(state),
        "modes",
        N * (level + 1),
        contour,
    )


if __name__ == "__main__":
    orientations()
    for params in [
        (2, 2),
        (2, 4),
        (3, 2),
        (3, 3),
        (3, 5),
        (4, 3),
        (5, 3),
        (6, 3),
        (6, 4),
        (4, 3, F(17, 7)),
        (5, 3, F(2, 7)),
    ]:
        check(*params)
