"""Independent product density, triangle and half-integer shift checks."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial, prod
from pathlib import Path
from flint import fmpq, fmpq_mat
import json, sys

ROOT = (
    Path(__file__).resolve().parents[2]
    / "explore/circuit-general/rational-pole-closure/wilson"
)
sys.path[:0] = [str(ROOT / x) for x in ("cubic", "even")]
import cubic, even, pair, sums

half = Q(1, 2)


def sign(j):
    return -1 if j % 2 else 1


def plus(*rows):
    return tuple(sum(c) for c in zip(*rows, strict=True))


def times(a, row):
    return tuple(a * v for v in row)


def powers(a):
    return [sign(i) * comb(a, i) for i in range(a + 1)]


@cache
def trigamma(m):
    offset = half if m % 1 else Q(1)
    assert m >= offset
    return -sum(1 / (offset + j) ** 2 for j in range(int(m - offset))), (
        half if offset == half else Q(1, 6)
    )


@cache
def density(A, B, C):
    # Collapse u,v to x=uv integrating u from x to 1.
    out = Counter()
    for i, r in enumerate(powers(A + C - 1), B - 1):
        for j, t in enumerate(powers(A + B - 1), C - 1):
            if i == j:
                out[i, 1] -= r * t
            else:
                out[j, 0] += Q(r * t, i - j)
                out[i, 0] -= Q(r * t, i - j)
    return [(i, d, k) for (i, d), k in out.items() if k]


def moment(A, B, C, s):
    n = A + B + C - 1
    assert s > n
    scale = Q(sign(n), prod(factorial(x - 1) for x in (A, B, C)))
    # Differentiate powers and logarithms n times before dividing by 1-x.
    terms = Counter()
    for i, d, c in density(A, B, C):
        k = s + i
        f = prod(k - j for j in range(n))
        terms[i, d] += c * f
        if d:
            terms[i, 0] += c * f * sum(1 / (k - j) for j in range(n))
    assert not sum(c for (i, d), c in terms.items() if not d)
    plain = Q(0)
    pi2 = Q(0)
    for (i, d), c in terms.items():
        if d:
            a, b = trigamma(s + i - n + 1)
            plain -= a * c
            pi2 -= b * c
        else:
            plain -= c * sum(1 / (s + j - n + 1) for j in range(i))
    return scale * plain, scale * pi2


def check_cubic():
    count = inputs = 0
    for n in range(3, 11):
        for A in range(1, n - 1):
            for B in range(1, n - A):
                C = n - A - B
                R, L = cubic.transform(A, B, C)
                inputs += 1
                for k in range(n - 1):
                    s = Q(2 * n + k, 2)
                    r = Q(str(R(fmpq(str(s)))))
                    l = Q(str(L(fmpq(str(s)))))
                    a, b = trigamma(s + 1)
                    expected = (r * (2 * s * s * a - 2 * s + 1) + l, r * 2 * s * s * b)
                    assert moment(A, B, C, s) == expected
                    count += 1
    return dict(shapes=inputs, product_density_moments=count)


# Coefficients in the order pi^2,1,zeta(3),log 2.
@cache
def base_sum(m, r):
    head = sum((half + j) ** (-m) for j in range(min(r, 0), max(r, 0)))
    return (half if m == 2 else 0, head if r < 0 else -head, 7 if m == 3 else 0, 0)


def rational(a, b, r):
    if not a:
        return base_sum(b, r)
    if not b:
        return base_sum(a, 0)
    if not r:
        return base_sum(a + b, 0)
    return times(Q(1, r), plus(rational(a, b - 1, r), times(-1, rational(a - 1, b, r))))


def check_sums():
    count = 0
    for family, m in [(1, 1), (2, 1), (2, 2)]:
        for j in range(-32, 33):
            inp = sums.Half()
            inp.put(1, 1, *([j + half] * m), kind=family)
            if m == 1:
                inp.put(-1, 1, half, kind=family)
            expected = (0, 0, Q(-7, 2) if m == 2 else 0, 0)
            for r in range(min(j, 0), max(j, 0)):
                if family == 1:
                    step = plus(
                        (half / (r + half), 0, 0, 0), times(-1, rational(2, m, r + 1))
                    )
                else:
                    step = plus((0, 0, 0, -2 / (r + half) ** m), rational(1, m, r + 1))
                expected = plus(expected, times(1 if j < 0 else -1, step))
            assert inp.total() == expected, (family, m, j, expected)
            count += 1
    return count


# Finite parts in the original x,y order. Each pair is [pi^2,1].
@cache
def integer(a, b):
    # Integral of y^a(1-y)^b with cutoffs epsilon^2/(1+epsilon^2), complement.
    if a >= 0 and b >= 0:
        return Q(factorial(a) * factorial(b), factorial(a + b + 1))
    if a >= 0:
        return integer(b, a)
    if b < 0:
        return Q(0)
    return sum(Q(c, a + i + 1) for i, c in enumerate(powers(b)) if i >= -a)


@cache
def end(c, d):
    # Finite constant of 2*arctan(t)*t^(2c+1)/(1+t^2)^(c+d+1) at infinity minus zero.
    def term(c, d):
        z = Q(1)
        val = Q(0)
        for j in range(-c):
            r = -c - 1 - j
            val += z * Q(2 * sign(r), 2 * r + 1)
            z *= Q(-c - d - 1 - j, j + 1)
        return val

    return -term(c, d) - term(d, c)


@cache
def triangle(a, b, c, d):
    if (a, b, c, d) == (0, 0, 0, 0):
        return half, Q(0)
    if a or b:
        x, y = a, b

        def term(i, j):
            return 0, integer(i + c, j + d)

        def nxt(i, j):
            return triangle(i, j, c, d)

    else:
        x, y = c, d

        def term(i, j):
            return 0, end(i, j) - integer(i, j)

        def nxt(i, j):
            return triangle(0, 0, i, j)

    if x > 0:
        return times(
            1 / (y + half),
            plus(times(x - half, nxt(x - 1, y + 1)), times(-1, term(x - 1, y))),
        )
    if x < 0:
        return times(
            1 / (x + half), plus(times(y - half, nxt(x + 1, y - 1)), term(x, y - 1))
        )
    if y > 0:
        return times(Q(1, y), plus(times(y - half, nxt(0, y - 1)), term(0, y - 1)))
    return times(
        1 / (y + half), plus(times(y + 1, nxt(0, y + 1)), times(-1, term(0, y)))
    )


def check_triangles():
    count = defect = 0
    for a, b, c, d in product(range(-5, 6), repeat=4):
        t = triangle(a, b, c, d)
        expected = pair.triangle(a, b, c, d)
        assert t == expected, (a, b, c, d, t, expected)
        u = triangle(d, c, b, a)
        defect += t != u
        count += 1
    return dict(terms=count, order_dependent=defect)


# Reconstruct the degree-two equal-shape kernel from one-dimensional moments.
def beta(t, m):
    return factorial(m - 1) / prod(t + j for j in range(m))


def block(k):
    y = half + k + 1
    choose = (k + 1) * (k + 2) * (k + 3)

    def B(t, m):
        return beta(t, m)

    def F(t):
        return (1 / t - 1 / (t + 2)) / 2 - 1 / (t + 1) ** 2

    def D(t):
        return F(t) - F(t + 1)

    def tail(t):
        return -sum(1 / (half + k + i) ** 2 for i in range(int(t - k - half)))

    shared = B(y, 3) ** 2
    off = F(y) * B(y, 3)
    both = D(y) * (B(y + 1, 2) - 2 * B(y, 2)) + D(y + 1) * B(y, 2)
    both += (B(y + 1, 4) * B(y, 2) + B(y, 4) * B(y + 1, 2)) / 2
    both += B(y, 4) * (1 / y**2 - 1 / (y + 1) ** 2)
    trig = 0
    for i, c in enumerate(powers(3)):
        for j, d in enumerate(powers(1)):
            both -= c * d * (tail(y + 1 + i) + tail(y + j)) / (2 * y + i + j)
            trig -= 2 * c * d / (2 * y + i + j)
    h = B(y + 1, 2) * B(y, 3) / 2
    lin = B(y, 2) - B(y + 1, 2) / 2
    lin += B(y - 1, 3) * (Q(3, 2) - sum(1 / (half + k + t) for t in range(3)))
    return tuple(
        choose * x
        for x in [shared, off, both, trig, h, lin * B(y, 3), -B(y - 1, 3) * B(y, 3)]
    )


def shifted(family, m, j):
    if not family:
        return base_sum(m, j)
    expected = (0, 0, Q(-7, 2) if m == 2 else 0, 0)
    for r in range(j):
        if family == 1:
            step = plus((half / (r + half), 0, 0, 0), times(-1, rational(2, m, r + 1)))
        else:
            step = plus((0, 0, 0, -2 / (r + half) ** m), rational(1, m, r + 1))
        expected = plus(expected, times(-1, step))
    return expected


def amplitudes():
    # Interpolate the full seven kernels in the same 18-dimensional domain.
    # Confirm at extra integers beyond the degree bound after clearing denominators.
    indices = list(product(range(6), range(1, 4)))

    def row(k):
        return [1 / (k + j + half) ** m for j, m in indices]

    def mat(table):
        return fmpq_mat([[fmpq(str(x)) for x in r] for r in table])

    X = mat([row(k) for k in range(18)]).solve(mat([block(k) for k in range(18)]))
    assert mat([row(k) for k in range(31)]) * X == mat([block(k) for k in range(31)])
    values = []
    for col, family in enumerate((0, 0, 0, 1, 0, 0, 2)):
        coeff = [Q(str(X[i, col])) for i in range(18)]
        assert not sum(coeff[::3])
        if family:
            assert not any(c for (_, m), c in zip(indices, coeff) if m > family)
        values.append(
            plus(
                *(
                    times(c, shifted(family, m, j))
                    for c, (j, m) in zip(coeff, indices)
                    if c
                )
            )
        )
    shared, off, both, trig, h, lin, harm = values
    return shared, off, plus(both, trig), h, plus(lin, harm)


def pp_crossed():
    # The z-primitive at min(X,Y) contributes twice X^2Y/2-X^3/6
    # on X<Y by symmetry (all terms separately integrable).
    # The lower bound reflected as (X,Y) -> (1-Y,X) contributes
    # X(1-Y)(Y-X)+(X+1-Y)(Y-X)^2/2+(Y-X)^3/3.
    from flint import fmpq_mpoly_ctx

    x, y = fmpq_mpoly_ctx.get(("x", "y")).gens()
    v = (
        6 * x * x * y
        - 2 * x**3
        - 6 * x * (1 - y) * (y - x)
        - 3 * (x + 1 - y) * (y - x) ** 2
        - 2 * (y - x) ** 3
    )
    a, b = plus(
        *(
            times(Q(str(c)), triangle(int(i), 0, int(j), 0))
            for (i, j), c in v.to_dict().items()
        )
    )
    return a, b, 0, 0


def verify_degree_two():
    from itertools import permutations, combinations

    shared, off, both, h, lin = amplitudes()
    crossed = pp_crossed()
    common = (0, Q(1, 4), 0, 0)
    i0, i1 = (0, Q(1, 18), 0, 0), (-Q(1, 3), Q(10, 3), 0, 0)

    def responses(order):
        a, b, c, d = order
        return [((a, b, c), b, -1), ((b, c, d), c, -1), (order, None, 1)]

    def one(E, F, u):
        T, i, _ = E
        U, j, _ = F
        if i is None or j is None or u not in T or u not in U:
            return (0,) * 4
        out = []
        for v, w in product(set(T) - {u}, set(U) - {u}):
            weight = Q(((i == u) - (i == v)) * ((j == u) - (j == w)), 2)
            if set(T) == set(U):
                val = i0 if v == w else i1
            elif v == w:
                val = times(Q(1, 6), shared)
            elif v in U or w in T:
                val = off
            else:
                val = both
            out.append(times(weight, val))
        return plus(*out)

    def double(E, F, u, v):
        T, i, _ = E
        U, j, _ = F
        if not {u, v} <= set(T) & set(U):
            return (0,) * 4
        if i is None and j is not None:
            return double(F, E, u, v)
        if j is not None:
            factor = (0, Q(1, 3), 0, 0) if set(T) == set(U) else shared
            if i in (u, v) and j in (u, v):
                return times(Q(1, 3) if i == j else Q(1, 6), factor)
            return times(-half if i in (u, v) or j in (u, v) else 1, factor)
        if U.index(u) // 2 == U.index(v) // 2:
            return (0,) * 4
        f = sign(U.index(u) + U.index(v))
        if i is None:
            if T.index(u) // 2 == T.index(v) // 2:
                return (0,) * 4
            f *= sign(T.index(u) + T.index(v))
            return times(
                f, common if T[T.index(u) ^ 1] == U[U.index(u) ^ 1] else crossed
            )
        if U[U.index(u) ^ 1] not in T:
            u, v = v, u
        return times(
            f, times(-1, lin) if i == u else plus(lin, times(-1, h)) if i == v else h
        )

    order = tuple(range(4))
    controls = {}
    for right in permutations(order):
        score = []
        for E, F in product(responses(order), responses(right)):
            score.extend(times(E[-1] * F[-1], one(E, F, k)) for k in order)
            score.extend(
                times(E[-1] * F[-1], double(E, F, *e)) for e in combinations(order, 2)
            )
        ans = times(Q(1, 16), plus(*score))
        assert ans == even.probability((1, 1, 1, 1), order, right, 1), (
            right,
            ans,
            even.probability((1, 1, 1, 1), order, right, 1),
        )
        controls["".join(str(k + 1) for k in right)] = list(map(str, ans))
    minor = ["1234", "1243", "1324", "1342"]
    d = fmpq_mat([[fmpq(x) for x in controls[k]] for k in minor]).det()
    assert d == fmpq(91, 442368)
    return dict(
        rows=len(controls),
        degree_two_blocks=[
            list(map(str, x)) for x in (shared, off, both, h, lin, crossed)
        ],
        witnesses={k: controls[k] for k in minor},
        determinant=str(d),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                cubic=check_cubic(),
                shifts=check_sums(),
                triangles=check_triangles(),
                quartic=verify_degree_two(),
            ),
            indent=2,
        )
    )
