"""Rank-(2,2) regular vacua by elimination over extensions of a prime field."""

from math import comb

from flint import nmod_mpoly_ctx
from flint import nmod_poly as P

M = 1000003
ctx = nmod_mpoly_ctx.get(["t", "u", "v", "x"], M)
t, u, v, x = ctx.gens()
p, q = 5, 7


def numerator(k, h):
    A = k + h
    X = 3**2 * t**k
    V = 11**2 * t**A
    a = pow(3, -A, M)
    b = pow(11, k, M)

    def factors(z, r, D):
        return (z * z * x * x - z * r * x + D) * (
            pow(z, -2, M) * x * x - pow(z, -1, M) * r * x + D
        )

    L = a * x**A * factors(q, v, V) - factors(p, v, V)
    R = b * factors(p, u, X) - x**k * factors(q, u, X)

    # Remainder modulo x^2 - r*x + C.
    def pair(G, r, C):
        a = b = 0 * t
        for i in range(G.degrees()[-1], -1, -1):
            a, b = (
                b + a * r,
                -C * a
                + ctx.from_dict(
                    {(l, m, n, 0): int(c) for (l, m, n, j), c in G.terms() if j == i}
                ),
            )
        return a, b

    L1, L0 = pair(L, u, X)
    R1, R0 = pair(R, v, V)

    def cf(G, i):
        return ctx.from_dict(
            {(l, m, 0, 0): int(c) for (l, m, n, j), c in G.terms() if n == i}
        )

    # Eliminate the quadratic in v, then substitute v=N/D.
    N = cf(L1, 2) * cf(L0, 0) - cf(L0, 2) * cf(L1, 0)
    D = cf(L0, 2) * cf(L1, 1) - cf(L1, 2) * cf(L0, 1)
    H = N.gcd(D)
    N, D = N // H, D // H

    def subst(G):
        a = 0 * t
        for i in range(G.degrees()[2], -1, -1):
            a = a * N + cf(G, i) * D ** (G.degrees()[2] - i)
        return a

    def reduce(G):
        while True:
            H = G.gcd(t * u * D)
            if H.is_constant():
                return G
            G = G // H

    F = reduce(L1.resultant(L0, 2))
    B = reduce(subst(R0))
    C = reduce(subst(R1))

    def univar(G):
        a = P([], M)
        for (i, j, l, s), val in G.terms():
            assert j == l == s == 0
            a[i] = int(val)
        return a

    RA = univar(F.resultant(B, 1))
    RB = univar(F.resultant(C, 1))
    G = RA.gcd(RB)
    return {
        "G": G,
        "F": F,
        "B": B,
        "C": C,
        "D": D,
        "N": N,
        "X": X,
        "V": V,
        "L0": L0,
        "L1": L1,
        "R0": R0,
        "R1": R1,
    }


def check_factor(d, f):
    # Arithmetic in F_M[t]/(f). Only regular simple lifts are retained.
    def invert(z):
        g, _, x = f.xgcd(z)
        assert g == 1
        return x % f

    T = P([0, 1], M) % f
    one = T**0

    def value(G, U, V):
        if isinstance(G, int):
            return one * G
        return sum(int(c) * T**i * U**j * V**l for (i, j, l, s), c in G.terms()) % f

    def to_p(G):
        a = [0 * one for _ in range(G.degrees()[1] + 1)]
        for (i, j, l, s), c in G.terms():
            assert l == s == 0
            a[j] = (a[j] + int(c) * T**i) % f
        while a and not a[-1]:
            a.pop()
        return a

    def gcd(a, b):
        while b:
            inv = invert(b[-1])
            while len(a) >= len(b):
                q = (a[-1] * inv) % f
                for i, y in enumerate(reversed(b)):
                    a[-1 - i] = (a[-1 - i] - q * y) % f
                while a and not a[-1]:
                    a.pop()
            a, b = b, a
        return a

    L = gcd(gcd(to_p(d["F"]), to_p(d["B"])), to_p(d["C"]))
    if len(L) != 2:
        return 0
    U = (-L[0] * invert(L[1])) % f
    R = value(d["D"], U, one)
    if not R:
        return 0
    V = value(d["N"], U, one) * invert(R) % f
    X = value(d["X"], U, V)
    Y = value(d["V"], U, V)
    if not X or not Y or not (U**2 - 4 * X) % f or not (V**2 - 4 * Y) % f:
        return 0
    if any(value(d[m], U, V) for m in ("L0", "L1", "R0", "R1")):
        return 0

    # Resultant of the two colour polynomials after a matter shift.
    def common(z):
        A = z * z * U - z * V
        B = Y - z * z * X
        return not (A**2 * X + A * B * U + B**2) % f

    if any(common(z) for z in [p, q, pow(p, -1, M), pow(q, -1, M)]):
        return 0
    jac = [
        [value(d[m].derivative(i), U, V) for i in range(3)]
        for m in ("L0", "L1", "R0", "R1")
    ]

    def det(J):
        a, b, c = J
        return (
            a[0] * (b[1] * c[2] - b[2] * c[1])
            + a[1] * (b[2] * c[0] - b[0] * c[2])
            + a[2] * (b[0] * c[1] - b[1] * c[0])
        ) % f

    assert any(det(jac[:i] + jac[i + 1 :]) for i in range(4))
    return f.degree()


def recover(k, h):
    d = numerator(k, h)
    seen = 0
    for f, m in d["G"].factor()[1]:
        if m == 1:
            seen += check_factor(d, f)

    odd = comb(k + h, 2) * comb(k, 2) + (k + 2 * h) * k + abs(h - k) * (k + h)
    mixed = 2 * h * k * (k + h)
    mobile = 2 * h * h + 5 * h
    assert seen == odd + mixed + mobile
    print(
        (k + h, -k),
        "odd",
        odd,
        "one pair",
        mixed,
        "two pairs",
        mobile,
        "verified",
        seen,
    )
    return seen


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    from math import gcd

    print("Prime", M, "p, q", p, q)
    counts = [
        recover(k, h) for k in range(1, 7) for h in range(1, 8 - k) if gcd(k, h) == 1
    ]
    print("Cases", len(counts), "regular geometric points", sum(counts))
