"""All four-point Wilson ring moments at a right angle."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from math import factorial, prod
import json
from flint import fmpq as Q, fmpq_poly as Poly, fmpz_mpoly_ctx

t = Poly([0, 1])
one = Poly([1])
half = Q(1, 2)
NAMES = ["1", "zeta(2)", "zeta(3)", "zeta(4)"]


@cache
def den(roots):
    return prod((t + i for i in roots), start=one)


def add_fraction(rows, roots, F):
    """Add the rational function F(t)/prod(t+root) to a partial fraction list."""
    if not F:
        return
    if not roots:
        rows[()] += F
        return
    q, r = divmod(F, den(roots))
    rows[()] += q
    for i, k in Counter(roots).items():
        # Coefficients through degree k-1 of r(z-i) / prod_{a!=i}(a+z-i).
        d = den(tuple(a - i for a in roots if a != i))
        g = r(t - i)
        h = []
        for j in range(k):
            a = (g[j] - sum(h[l] * d[j - l] for l in range(j))) / d[0]
            rows[(i, k - j)] += a
            h.append(a)


def empty():
    rows = defaultdict(lambda: Q(0))
    rows[()] = Poly([])
    return rows


@cache
def inner(i, j, u, v, delta):
    """Sum the second beta index first. Delta=0 adjacent, 1 alternating."""
    d = 1 + u + v + delta
    roots = tuple(range(i + v + delta, i + v + delta + u + 2)) + tuple(
        range(j + u + delta, j + u + delta + v + 2)
    )
    c = Q(factorial(1 + u) * factorial(1 + v), factorial(d))
    R = empty()
    S = Poly([])
    simple = Poly([])
    for e, m in Counter(roots).items():
        A = c * prod((a - e - t for a in range(1, d + 1)), start=one)
        other = tuple(p - e for p in roots if p != e)
        A = A / prod(other)
        if m == 2:
            D = A
            A = -A.derivative() - A * sum(Q(1, p) for p in other)
            S += D
            for r in range(e):
                add_fraction(R, (r, r), -D)
        simple += A
        for r in range(e):
            add_fraction(R, (r,), -A)
    assert not simple
    return R, S


@cache
def fac(J, d):
    F = prod((t + i + half for i in range(J)), start=one) / factorial(J)
    if d < 0:
        return F
    if d % 2:
        F, r = divmod(F, t + Q(d, 2))
        assert not r
    return F / 2


@cache
def polys(alternating):
    """Return the five geometries in a common polynomial ring."""
    R = fmpz_mpoly_ctx.get(tuple("abPQXYulr"))
    a, b, P, T, X, Y, u, l, r = R.gens()
    if not alternating:
        yield_data = [(P + (1 - P) * u, 1 - (1 - T) * u, -1)]
    else:
        yield_data = []
        for sg, flip in product((-1, 1), (False, True)):
            ysame = (sg == -1) != flip
            y = Y if ysame else 1 - Y
            x = X if not flip else 1 - X
            U = y - sg * u * (Y if flip else X * P)
            V = 1 - x - sg * u * (X if ysame else Y * T)
            yield_data.append((U, V, sg * u))
    out = []
    for U, V, h in yield_data:
        A = (1 - a) * l + a * U
        B = (1 - b) * r + b * V
        D = 1 - a * b * P * T * h * h
        L = A + a * P * h * B
        M = B + b * T * h * A
        out.append(((1 - a) * (1 - b), (L, D - L, M, D - M)))
    return out


def expansion(jets, alternating):
    """Eliminate the uniform variables on the two spoke splits and adjacent gap."""
    data = defaultdict(lambda: Q(0))
    for jac, nums in polys(alternating):
        num = jac * prod(f**e for f, e in zip(nums, jets))
        for (a, b, i, j, u, v, d, l, r), w in num.terms():
            den0 = (l + 1) * (r + 1)
            if not alternating:
                den0 *= d + 1
                d = -1
            data[a, b, i, j, u, v, d] += Q(w, den0)
    return {z: v for z, v in data.items() if v}


def collect(data, J, delta):
    R, S = empty(), empty()
    for (a, b, i, j, u, v, d), w in data.items():
        assert i <= a and j <= b
        assert d <= a + b and d <= 2 * J
        if d == a + b:
            assert i + v >= a and j + u >= b
        F = w * fac(J, d)
        roots = (a, b) + ((d // 2,) if d >= 0 and d % 2 == 0 else ())
        X, Y = inner(i, j, u, v, delta)
        add_fraction(S, roots, F * Y)
        add_fraction(R, roots, F * X[()])
        for k, c in X.items():
            if k and c:
                add_fraction(R, roots + (k[0],) * k[1], F * c)
    return R, S


def evaluate(R, S, delta):
    # S has degree at infinity at most -3, no polynomial part or simple sum.
    assert not S[()] and not R[()]
    assert all(not k or not v or k[1] <= 2 for k, v in S.items())
    assert all(not k or not v or k[1] <= 2 + delta for k, v in R.items())
    assert not sum(v for k, v in S.items() if k and k[1] == 1)
    assert not sum((1 if k[1] == 2 else -k[0]) * v for k, v in S.items() if k)
    out = [Q(0) for _ in NAMES]
    for k, coef in S.items():
        if not k or not coef:
            continue
        j, n = k
        if n == 2:
            # Inclusive half-integer double sum.
            out[3] += Q(75, 4) * coef
        for a in range(j):
            w = coef / (half + a) ** n
            out[1] -= 3 * w
            out[0] += w * sum(1 / (half + i) ** 2 for i in range(a))
            add_fraction(R, (j,) * n + (a, a), Poly([coef]))
    assert not R[()]
    residue = 0
    for k, coef in R.items():
        if not k or not coef:
            continue
        j, n = k
        assert 1 <= n <= 4
        if n == 1:
            residue += coef
        else:
            out[n - 1] += coef * (2**n - 1)
        out[0] -= coef * sum(1 / (half + i) ** n for i in range(j))
    assert not residue
    return tuple(out)


def moment(jets, alternating):
    data = expansion(jets, alternating)
    R, S = collect(data, sum(jets), int(alternating))
    return evaluate(R, S, int(alternating))


def geometry():
    """Grounded response versus the folded current polynomials."""
    from flint import fmpq_mat

    count = 0
    for alt in (False, True):
        branches = list(product((-1, 1), (False, True))) if alt else [(0, False)]
        ijkl = (0, 2, 1, 3) if alt else (0, 1, 2, 3)
        for n in range(1, 13):
            a, b, P, T, h, l, r = [Q(n + k, n + 2 * k + 7) for k in range(1, 8)]
            X = T * (1 - P) / (1 - P * T)
            Y = P * (1 - T) / (1 - P * T)
            for (sg, flip), (_, poly) in zip(branches, polys(alt), strict=True):
                if alt:
                    x = 1 - X if flip else X
                    y = 1 - Y if (sg == 1) != flip else Y
                    w = x * y + sg * h * X * Y
                    lengths = (x - w, w, y - w, 1 - x - y + w)
                else:
                    x, y = X, Y
                    lengths = (x, h * (1 - x - y), y, (1 - h) * (1 - x - y))
                assert min(lengths) > 0 and sum(lengths) == 1
                RA = x * (1 - x) * (1 - a) / a
                RB = y * (1 - y) * (1 - b) / b
                spoke = [(1 - l) * RA, l * RA, (1 - r) * RB, r * RB]
                matrix = [[Q(0)] * 4 for _ in range(4)]
                for j, d in enumerate(lengths):
                    for p, i in ((j, 1), ((j + 1) % 4, -1)):
                        for q, k in ((j, 1), ((j + 1) % 4, -1)):
                            matrix[p][q] += i * k / d
                rhs = [Q(0)] * 4
                for j, i in enumerate(ijkl):
                    matrix[i][i] += 1 / spoke[j]
                    if j < 2:
                        rhs[i] = 1 / spoke[j]
                V = fmpq_mat(matrix).solve(fmpq_mat([[q] for q in rhs]))
                raw = [
                    (1 - V[i, 0] if j < 2 else V[i, 0]) / spoke[j]
                    for j, i in enumerate(ijkl)
                ]
                den = 1 - a * b * P * T * (h * h if alt else 1)
                assert sum(raw[:2]) == sum(raw[2:])
                for numerator, current in zip(poly, raw):
                    values = (a, b, P, T, X, Y, h, l, r)
                    test = (
                        sum(
                            c * prod(z**e for z, e in zip(values, term))
                            for term, c in numerator.terms()
                        )
                        / den
                    )
                    assert test == current / (raw[0] + raw[1])
                    count += 1
    return count


def angular():
    """Check Jacobians, rationalization and elementary product integration."""
    import sympy as s

    P, Q, a, b, r, u, t, c = s.symbols("P Q a b r u t c", positive=True)
    X = Q * (1 - P) / (1 - P * Q)
    Y = P * (1 - Q) / (1 - P * Q)
    assert not s.cancel(
        s.Matrix([X, Y]).jacobian([P, Q]).det() + (1 - P) * (1 - Q) / (1 - P * Q) ** 3
    )
    assert not s.cancel(
        (1 - X - Y) ** 2 * P * Q - (1 - P * Q) ** 2 * X * Y * (1 - X) * (1 - Y)
    )
    assert not s.cancel(s.Matrix([P, t**2 / P]).jacobian([P, t]).det() - 2 * t / P)
    assert not s.cancel((a**-2 - 1) * 2 * a**-3 * a**5 - 2 * (1 - a**2))
    W = (1 + c**2) * u / (1 + c * c * u * u)
    assert not s.cancel(
        1
        - (2 * c * W / (1 + c * c)) ** 2
        - ((1 - c * c * u * u) / (1 + c * c * u * u)) ** 2
    )
    assert not s.cancel((1 - W) * (1 + c * c * u * u) - (1 - u) * (1 - c * c * u))
    H = s.acos(-u) / s.sqrt(1 - u * u)
    assert not s.simplify(
        s.diff(H, u, 2)
        - 3 * u / (1 - u * u) ** 2
        - (1 + 2 * u * u) * s.acos(-u) / (1 - u * u) ** s.Rational(5, 2)
    )
    n = 0
    for i, j in product(range(9), repeat=2):
        F = (
            (r ** (2 * j) - r ** (2 * i)) / (2 * (i - j))
            if i != j
            else -(r ** (2 * j)) * s.log(r)
        )
        assert not F.subs(r, 1)
        assert not s.cancel(s.diff(F / r ** (2 * j), r) + r ** (2 * i - 2 * j - 1))
        n += 1
    return n


def check():
    from flint import fmpq_mat

    result = {"grounded_currents": geometry(), "product_tests": angular()}
    for alt in (False, True):
        table = {}
        tests = 0
        for degree in range(5):
            for j in product(range(degree + 1), repeat=4):
                if sum(j) != degree:
                    continue
                val = table[j] = moment(j, alt)
                if not alt:
                    assert not val[2]
        expected = (26, 15, -7, -Q(75, 2)) if alt else (-48, -18, 0, 75)
        assert table[(0, 0, 0, 0)] == expected
        for (a, b, c, d), x in table.items():
            assert x == table[b, a, d, c] == table[c, d, a, b]
            if alt:
                assert x == table[b, a, c, d] == table[a, b, d, c]
            if a + b + c + d < 4:
                for i in (0, 2):
                    left = [a, b, c, d]
                    right = left.copy()
                    left[i] += 1
                    right[i + 1] += 1
                    assert (
                        tuple(
                            v + w
                            for v, w in zip(table[tuple(left)], table[tuple(right)])
                        )
                        == x
                    )
                    tests += 1
        rows = [(0, 0, 0, 0), (2, 0, 0, 0), (4, 0, 0, 0)]
        if alt:
            rows.append((2, 0, 2, 0))
        determinant = fmpq_mat(
            [[u for i, u in enumerate(table[r]) if alt or i != 2] for r in rows]
        ).det()
        assert determinant
        extra = (2, 2, 2, 0)
        table[extra] = moment(extra, alt)
        result["alternating" if alt else "adjacent"] = dict(
            coordinates=NAMES,
            checks=tests,
            determinant=str(determinant),
            moments={
                "".join(map(str, k)): list(map(str, x))
                for k, x in table.items()
                if all(i % 2 == 0 for i in k)
            },
        )
    return result


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
