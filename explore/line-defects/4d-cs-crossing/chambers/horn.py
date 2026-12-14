"""Exact compact checks of the Horn equations at orders one and five."""

import json
from itertools import product
from math import factorial as fac, comb, prod
import sympy as sp
from flint import fmpq as R
from fifth import T, G, adj, b, c, d, x, y


def five(max_degree=2):
    polys = [T, adj(G, 0, 0), adj(G, 3, 3)]
    D = (b + x + c) * (c + y + d) - c * c
    M = [int(sum(f.coeffs())) for f in polys]
    assert M == [21, 13, 13]
    powers = (1, 2, 2)
    full = (1 << 7) - 1

    def degrees(m):
        return [
            sum(b for j, b in enumerate(m) if (i >> j) & 1) for i in range(full + 1)
        ]

    def depths(F):
        return list(map(min, zip(*(degrees(e) for e in F.to_dict()))))

    minima = [depths(f) for f in polys]
    pred = [[i ^ (1 << b) for b in range(7) if (i >> b) & 1] for i in range(full + 1)]
    # A minimizing monomial must exist throughout every ordered cone.
    for f, lo in zip(polys, minima):
        counts = 0
        for e in f.to_dict():
            deg = degrees(e)
            v = [1] + [0] * full
            for i in range(1, full + 1):
                if deg[i] == lo[i]:
                    v[i] = sum(v[j] for j in pred[i])
            counts += v[-1]
        assert counts == fac(7)
    moments = {}
    count = 0
    for multi in product(range(max_degree + 1), repeat=3):
        if sum(multi) > max_degree:
            continue
        r = [u + v for u, v in zip(powers, multi)]
        lo = [sum(u * v for u, v in zip(r, ell)) for ell in zip(*minima)]
        moment = R(0)
        for alpha, k in (
            (D * prod(f**e for f, e in zip(polys, multi))).to_dict().items()
        ):
            net = [u - v for u, v in zip(degrees(tuple(a + 2 for a in alpha)), lo)]
            assert net[-1] == 0 and min(net[1:-1]) >= 1
            z = [R(1)] + [R(0)] * full
            for i in range(1, full):
                z[i] = sum((z[j] for j in pred[i]), R(0)) / net[i]
            moment += sum((z[j] for j in pred[full]), R(0)) * int(k)
            count += 1
        moments[multi] = moment / prod(a**j for a, j in zip(M, r))
    initial = []
    for n in range(max_degree + 1):
        f = sum(
            (
                (-1) ** sum(multi)
                * comb(n + 4, n - sum(multi))
                * prod(comb(e + p - 1, e) for e, p in zip(multi, powers))
                * k
                for multi, k in moments.items()
                if sum(multi) <= n
            ),
            R(0),
        )
        assert 0 < f <= moments[0, 0, 0] * comb(n + 4, 4) * R(20, 21) ** n
        initial.append(f)

    # Rational upper and lower bounds for pi via Machin's identity
    def atan(q, n):
        return sum(
            (R((-1) ** i, (2 * i + 1) * q ** (2 * i + 1)) for i in range(n)), R(0)
        )

    pi_lo = 16 * atan(5, 12) - 4 * atan(239, 13)
    pi_hi = 16 * atan(5, 13) - 4 * atan(239, 12)

    def period(p):
        return 31 * p**6 / 2520 + 259 * p**4 / 360 + 28 * p**2 / 3 - 174

    lower = sum(initial, R(0))
    upper = lower + initial[0] * (
        21**5
        - sum((comb(n + 4, 4) * R(20, 21) ** n for n in range(max_degree + 1)), R(0))
    )
    assert lower < period(pi_lo) < period(pi_hi) < upper
    return dict(
        charts=fac(7),
        normalizations=M,
        monomials=count,
        initial=list(map(str, initial)),
    )


def angular():
    s, y = sp.symbols("s y")
    rows = []
    for eta in [
        sp.Rational(1, 2),
        -sp.Rational(1, 2),
        sp.Rational(3, 5),
        -sp.Rational(3, 5),
    ]:
        for rev in (False, True):
            A, B, C = 1, 2 * (1 + eta), 2 * (1 + eta)
            if rev:
                A, C = C, A
            P = 1 - s + s * (A + B * y + C * y * y) / 5
            L = sp.Poly(sp.expand((1 - P) / s), y)
            coeffs = [1 - A / sp.Integer(5), 1 - (A + B / 2) / 5, 1 - (A + B + C) / 5]
            assert all(abs(z) <= 1 - (1 - abs(eta)) * sp.Rational(1, 5) for z in coeffs)
            values = []
            for n in range(12):
                simple = sum(val / (i + 1) for (i,), val in (L**n).terms())
                direct = 0
                for i in range(n + 1):
                    for j in range(n + 1 - i):
                        k = n - i - j
                        u = j + 2 * k
                        direct += (
                            sp.Rational(
                                fac(n) * fac(u) * fac(2 * n - u),
                                fac(i) * fac(j) * fac(k) * fac(2 * n + 1),
                            )
                            * coeffs[0] ** i
                            * (2 * coeffs[1]) ** j
                            * coeffs[2] ** k
                        )
                assert simple == direct
                values.append(simple)
            # First-order inhomogeneous equation, certified before integration.
            a, b, c = 1 - s + s * A / 5, s * B / 5, s * C / 5
            delta = sp.expand(4 * a * c - b * b)
            m = -sp.diff(delta, s) / (2 * delta)
            U, V = sp.symbols("U V")
            num = U + V * y
            eq = sp.Poly(-sp.diff(P, s) - m * P - V * P + num * sp.diff(P, y), y)
            sol = sp.solve(eq.all_coeffs(), [U, V], dict=True)[0]
            assert all(sp.cancel(z.subs(sol)) == 0 for z in eq.all_coeffs())
            boundary = (num / P).subs(sol)
            source = boundary.subs(y, 1) - boundary.subs(y, 0)
            series = sum(v * s**n for n, v in enumerate(values))
            residual = sp.cancel(sp.diff(series, s) - m * series - source)
            assert residual.as_leading_term(s).as_powers_dict()[s] >= len(values) - 1
            rows.append(dict(eta=str(eta), reverse=rev, values=list(map(str, values))))
    return rows


if __name__ == "__main__":
    print(json.dumps(dict(angular=angular(), fifth=five()), indent=2, sort_keys=True))
