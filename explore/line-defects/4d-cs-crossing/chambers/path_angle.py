"""Finite-angle Gaussian faces, current-independent reductions and moving letters."""

from itertools import combinations
import json
import sympy as h
from path_jets import check, x, y, z, s, v, t, G, Q, W, Y, Z, T, a, b


def moments(stop=24):
    # Independently compare to integral moments from path_taylor (1),(2).
    alpha, r, l, C, D0, D1 = h.symbols("alpha r l C D0 D1")
    # l is the boundary coefficient (M^{-1}L)_i / sqrt(M_jj).
    moment = [2 * C]
    for k in range(1, stop + 2):
        lowered = (k - 1) * alpha * moment[k - 2] if k > 1 else 0
        moment.append(
            h.expand(lowered / 2 + h.gamma(h.Rational(k, 2)) * l * r ** (k - 1) / 4)
        )
    # arccos(q)/sqrt(1-q*q)
    F = [h.pi / 2, -h.S.One]
    for m in range(1, stop):
        F.append(F[m - 1] * m / (m + 1))
    JL, JT = [h.S.Zero], [h.S.Zero]
    for m in range(stop + 1):
        JL.append(h.expand(l * r**m * F[m] / 4 - alpha * JT[-1]))
        JT.append(h.expand((C if m == 0 else 0) - JL[-2]))
    tests = 0
    for m in range(stop):
        # The shortened recurrences have a zero coefficient at index 0 for power -1.
        full = (D0 + D1) * JL[m + 1] + D1 * (m + 1) * (JT[m + 2] - JT[m])
        f = h.Rational((-2) ** m, h.factorial(m)) * h.gamma(h.Rational(m + 1, 2)) / 2
        old = f * (
            (D0 - m * D1) * moment[m + 1]
            + h.Rational(m * (m + 1), 2) * D1 * moment[m - 1]
        )
        check(full - old)
        tests += 1
    return tests


def faces():
    b1 = v * (t + z + x) + t * x
    R = Q * (t + z + x) - x * x
    check(Q * Y - G - v * b1 - x * a, a - b1 - x * s + v * z)
    swap = {x: v, v: x, s: z, z: s}
    check(*[i.xreplace(swap) - j for i, j in [(Q, Q), (Y, Y), (G, G), (Z, R), (a, b1)]])
    for i, j, k, f, g, d, e in [
        (R, Z, b, -b1, -a, -v, -x),
        (R, T, z * Q + x * y, -b1, a - b1, -v - x, x),
        (T, Z, s * Q + v * y, b1 - a, -a, v, -v - x),
    ]:
        check(
            i * j - k**2 - G * Q,
            i * d + k * e - Q * f,
            k * d + j * e - Q * g,
            f * d + g * e - Q * Y + G,
        )
    return 3


def boundaries():
    # Adjacent letters and real roots.
    c, r, q, a0, b0, t0, k = h.symbols("c r q a0 b0 t0 k")
    sigma2 = 1 - c * c
    check(
        sigma2
        + c**2 * (1 - r * r) / (1 + q**2)
        - (1 - c**2 * r**2 + sigma2 * q**2) / (1 + q * q)
    )
    y2 = (1 + a0 * a0) ** 2 - 4 * c * c * a0 * a0
    check(
        (1 - c * c * r * r).subs(r, 2 * a0 / (1 + a0 * a0)) - y2 / (1 + a0 * a0) ** 2,
        y2 - sigma2 * (1 + a0 * a0) ** 2 - c * c * (1 - a0 * a0) ** 2,
    )
    for i in [-1, 1]:
        for j in [-1, 1]:
            p = (i * h.I + j * t0) / k
            check(
                h.rem(
                    h.together(2 * p - i * h.I * k * (1 - p**2)).as_numer_denom()[0],
                    t0**2 - k**2 + 1,
                    t0,
                )
            )
    # Opposite uses the signed gamma chart before folding.
    P, g, B, E, f, u, w, A, K = h.symbols("P g B E f u w A K")
    patch = {
        x: w * (1 - u),
        v: w * u,
        s: A * f - w * u,
        z: A * (1 - f) - w * (1 - u),
        y: 1 - w,
    }
    C = 1 - w * w / A
    D = t + A * f * (1 - f)
    G0 = Y.xreplace(patch) * C - A * w**2 * (u - f) ** 2
    check(
        (x * s - v * z).xreplace(patch) - A * w * (f - u),
        T.xreplace(patch) - A * C,
        Y.xreplace(patch) - A * D,
        G.xreplace(patch) - G0,
    )
    eta2 = E**2 * (u - f) ** 2 / (f * (1 - f))
    ratio = h.cancel(
        (P**2 * B**2 * eta2).subs(
            {P**2: w * (1 - w / A) / C, B**2: A * f * (1 - f) / D, E**2: w / (A - w)}
        )
    )
    check(
        ratio - (x * s - v * z).xreplace(patch) ** 2 / (T * Y).xreplace(patch),
        G0 / Y.xreplace(patch) - C * (1 - ratio),
        sigma2
        + c * c * (1 - r * r) / (1 + E**2 * P**2)
        - (1 - c * c * r * r + sigma2 * E**2 * P**2) / (1 + E**2 * P**2),
    )
    # Full g-letter set. No compatibility assumptions on the two folds.
    glist = [0, r / P] + [
        eps * i for i in (1, P, 1 / P, K / P, P / K) for eps in (1, -1)
    ]
    allowed = [P, P - 1, P + 1, P - r, P + r, P - K, P + K, P**2 + 1] + [
        P**2 - i * j for i in (1, -1) for j in (K, K * K, r, r * K)
    ]

    def factors(f):
        return {
            h.Poly(i, P).monic().as_expr() for i, e in h.factor_list(f)[1] if i.has(P)
        }

    subset = set().union(*map(factors, allowed))
    for i, j in combinations(glist, 2):
        for f in h.cancel(i - j).as_numer_denom():
            assert factors(f) <= subset
    return {
        "adjacent_discriminant": str(h.factor(h.discriminant(y2, a0))),
        "opposite_pairs": len(list(combinations(glist, 2))),
    }


def long_angle():
    P, R, u, w, s, k, a, b = h.symbols("P R u w s k a b")
    A = 1 - u * w
    d = u + w
    ell = P + u
    D = 1 + ell**2
    data = [s * u * D + P, ell + w - s * w * D, s * A * D - P * (ell + w)]
    discr = [1 + k**2 * u**2, 1 + k**2 * w**2, d**2 + k**2 * A**2]
    check(
        *(
            h.discriminant(i, P) - j.subs(k**2, 4 * s * (1 - s))
            for i, j in zip(data, discr)
        )
    )

    # Test all pairwise differences of R letters and all lower tau endpoints.
    def factors(g, q):
        return {
            h.Poly(f, q).monic().as_expr() for f, e in h.factor_list(g)[1] if f.has(q)
        }

    def allf(g, q):
        return set().union(*(factors(f, q) for f in h.cancel(g).as_numer_denom()))

    old = [P, ell, u * ell + 1, D, ell + w, w * ell - 1]
    counters = []
    for branch in range(4):
        R0 = w * P / u if branch < 2 else A / u
        extra = {1: [-w * D, -s * w * D], 3: [-A * D / P, -s * A * D / P]}.get(
            branch, []
        )
        L = [P / u, R / w, P / u, P * R / A][branch]
        rpoles = [0, -ell - w, R0] + extra
        ppoles = old + [data[0]] + {1: [data[1]], 3: [data[2]]}.get(branch, [])
        qlist = set().union(*(allf(i, P) for i in ppoles))
        rlist = set().union(*(allf(R - i, R) for i in rpoles))
        for i in (L, L + D, L + s * D):
            assert allf(i, R) <= rlist
            assert allf(i.subs(R, 0) if i.has(R) else i, P) <= qlist
        for i, j in combinations(rpoles, 2):
            assert allf(i - j, P) <= qlist
        counters.append(len(list(combinations(rpoles, 2))))
    U = 2 * a / (k * (1 - a**2))
    W = 2 * b / (k * (1 - b**2))
    t = k * (1 - b**2) / (2 * b)
    comb = (t - U) / (1 + t * U)
    check(
        discr[0].subs(u, U) - ((1 + a * a) / (1 - a * a)) ** 2,
        discr[1].subs(w, W) - ((1 + b * b) / (1 - b * b)) ** 2,
        (discr[2] / A**2).subs({u: U, w: comb}) - k**2 * (1 + b * b) ** 2 / (4 * b * b),
    )
    return {"differences": counters, "discriminants": list(map(str, discr))}


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "long_faces": faces(),
                "series_orders": moments(),
                "boundary": boundaries(),
                "arc": long_angle(),
            },
            indent=2,
            sort_keys=True,
        )
    )
