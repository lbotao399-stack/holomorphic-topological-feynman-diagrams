"""Fixed-rank extremal amplitudes from the displaced two-branch kernel."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import comb, factorial

from sympy import Matrix, eye, trace, zeros


def fan(r, s):
    # Coefficient for the two matched ghost jets and squared spectator wave.
    return Fraction(
        comb(2 * r, r) * comb(2 * s, s) * (s + 1),
        (r + 1) * (r + s + 1) * (2 * r + 2 * s + 2) * (2 * r + 2 * s + 3),
    )


def displaced(r, s, drop_cross=False):
    # Keep the two displaced slots separate. Variables are
    # p+,p-,q+,q-,w-,r1,r3,r2,r4. w+ is killed by the spectator projection.
    limit = (r + 1, s, r + 1, s, 2)
    one = (0,) * 9
    P, M, Q, N, W, U, V, B, D = range(9)

    def step(poly, factor):
        result = defaultdict(int)
        for key, val in poly.items():
            for sign, *term in factor:
                z = list(key)
                for i in term:
                    z[i] += 1
                if any(z[i] > limit[i] for i in range(5)):
                    continue
                result[tuple(z)] += sign * val
        return {key: val for key, val in result.items() if val}

    a = [(1, P, W)]
    b = [(1, Q, W)]
    if not drop_cross:
        a.extend([(1, V, P, N), (-1, V, M, Q)])
        b.extend([(1, U, Q, M), (-1, U, N, P)])
    poly = step(step({one: 1}, a), b)
    for n, i, j in [(2 * r, P, Q), (2 * s, M, N)]:
        # The contribution from a hit on the surviving scalar or either
        # contracted letter. Each displacement is differentiated literally.
        delta13 = [(1, U, i), (-1, B, U, i), (-1, B, V, j)]
        delta23 = [(1, V, j), (-1, D, U, i), (-1, D, V, j)]
        free = []
        if i == M:
            free.append((1, W))
            delta13.append((-1, B, W))
            delta23.append((-1, D, W))
        for _ in range(n):
            poly = step(poly, free + delta13 + delta23)
    value = Fraction()
    for key, c in poly.items():
        assert key[:5] == limit
        u, v, b, d = key[5:]
        value += Fraction(
            c * factorial(b) * factorial(d), (u + 1) * (v + 1) * factorial(b + d + 3)
        )
    return value


def root_strings():
    # Tr_R(X+tU)^(2k) evaluated at t^k by a noncommutative convolution.
    count = 0
    for dimension in range(2, 8):
        x, y = zeros(dimension), zeros(dimension)
        for j in range(1, dimension):
            x[j - 1, j] = j
            y[j, j - 1] = dimension - j
        h = x * y - y * x
        assert h * x - x * h == 2 * x and h * y - y * h == -2 * y
        for i, j, l in ((1, 2, 3), (-2, 0, 1), (1, -1, 0)):
            u = i * x + j * h + l * y
            coeff = [eye(dimension)]
            for degree in range(1, 13):
                coeff = [
                    (coeff[t] * x if t < degree else zeros(dimension))
                    + (coeff[t - 1] * u if t else zeros(dimension))
                    for t in range(degree + 1)
                ]
                if degree % 2:
                    continue
                k = degree // 2
                assert all(trace(v) == 0 for v in coeff[:k])
                assert trace(coeff[k]) == l**k * trace(h**degree)
                count += 1
    print("Base-trace leading coefficients in six sl2 representations", count)


def su_test():
    # Independent non-root directions for sl_N. Raising by 2 Tr in the
    # fundamental. A Hessian is reconstructed with both orders of the slots.
    count = 0
    for N in range(2, 6):
        units = [eye(N)[:, i] * eye(N)[j, :] for i, j in product(range(N), repeat=2)]
        x, y = units[1], units[N]
        h = x * y - y * x
        for case in (0, 1, 2):
            u = Matrix(
                N, N, lambda i, j, case=case: ((3 * i + 7 * j + i * j + case) % 11) - 3
            )
            u = u - trace(u) * eye(N) / N
            for k in range(1, 6):
                powers = [eye(N)]
                for degree in range(1, 2 * k + 1):
                    powers = [
                        (powers[j] * x if j < degree else zeros(N))
                        + (powers[j - 1] * u if j else zeros(N))
                        for j in range(degree + 1)
                    ]
                assert trace(powers[k]) == trace(h ** (2 * k)) * trace(x * u) ** k
                count += 1

        def hessian(p, q, h=h):
            return 4 * trace((h * h * p + h * p * h + p * h * h) * q)

        def contract(a, b, x=x, y=y, units=units, N=N, hessian=hessian):
            # Inserts actual dual matrix units at the quartic trace.
            def response(t, c, z):
                return trace(c * (t * z - z * t))

            p = sum((response(t, a, x) * t.T / 2 for t in units), zeros(N))
            q = sum((response(t, b, y) * t.T / 2 for t in units), zeros(N))
            assert trace(p) == trace(q) == 0
            return hessian(p, q)

        assert contract(x, y) == 0 and contract(y, x) == -6
        assert 2 * trace(h * (y * x - x * y) / 4) == -1
    print(
        "Full sl_N matrix tests", count, "quartic ordered colours 0 and -6 for N=2..5"
    )


def matching(labels):
    # Check compatible pairs by exhaustion in lexicographic order of
    # (total derivative count, plus count).
    remaining = set(labels)
    for r, s in labels:
        matches = [
            (i, j)
            for i, j in product(remaining, repeat=2)
            if i[0] + j[0] == 2 * r and i[1] + j[1] == 2 * s
        ]
        assert matches == [((r, s), (r, s))]
        remaining.remove((r, s))


def costs():
    labels = [(r, t - r) for t in range(20) for r in range(t + 1)]
    matching(labels)
    print("Forced matching", len(labels), "distinct jets per root")
    for m in (2, 3, 4, 5, 6, 8, 10, 15, 25, 50, 100, 200):
        k = m - 1
        keep = labels[: k - 1]
        jets = sum(2 * (r + s) for r, s in keep)
        d = 0
        while (d + 1) * (d + 2) // 2 <= k - 1:
            d += 1
        assert jets == 2 * (d - 1) * d * (d + 1) // 3 + 2 * d * (
            k - 1 - d * (d + 1) // 2
        )
        needed = max(0, 2 * m - 6)
        parts = []
        j = 1
        while len(parts) < needed:
            parts.extend([j] * (3 * (j + 1)))
            j += 1
        minimum = max(0, sum(parts[:needed]) - 2 * (2 * m - 3))
        assert minimum <= jets
        print("m", m, "SU(2) input derivatives lower", minimum, "witness", jets, end="")
        if m <= 10:
            value = Fraction(2 * k * factorial(k) ** 2)
            for r, s in keep:
                value *= 12 * fan(r, s)
            print(" coefficient in units of -i(g/(32 pi^2))^(2m-3)", value)
        else:
            print()


if __name__ == "__main__":
    for r, s in product(range(5), repeat=2):
        integral = displaced(r, s)
        assert integral == fan(r, s), (r, s, integral, fan(r, s))
        assert (displaced(r, s, True) == integral) == (s == 0)
    print("25 full displaced moments, 20 failed controls dropping cross determinants")
    print(
        "First moments",
        [(r, s, str(fan(r, s))) for r, s in ((0, 0), (0, 1), (1, 0), (1, 1))],
    )
    root_strings()
    su_test()
    costs()
