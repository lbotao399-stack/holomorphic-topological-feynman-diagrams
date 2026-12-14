"""Two exact periods for every terminal-area power on the two chain families."""

from fractions import Fraction as Q
from math import comb, factorial, prod
from hashlib import sha256
import json
from turn_marked import S, harmonic, residues, PI2
from fixed_marked import rise, terminal


def prefactor(p, m):
    # Factor before the unsimplified angular expansion.
    return (
        Q(p * (p + 2 * m + 7), 2)
        * Q(4, (m + 1) * (m + 2) ** 2)
        * Q(factorial(p + 3) * factorial(p - 1), factorial(2 * p + 3))
    )


def raw(p, m, t):
    # Independent beta formula for H_m(t).
    j = t - p

    def beta(a, b):
        return Q(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))

    a = t + m + Q(9, 2)
    y = Q(factorial(t), rise(m + Q(3, 2), t + 3) * 8)
    y -= (beta(2 * m + 3, 2 * t + 2) / (a - 2) + 2 * beta(2 * m + 4, 2 * t + 3)) / (
        4 * (a - 1)
    )
    num = prod(rise(u, j) for u in (p + m + Q(9, 2), p + 4, p, p + m + 4))
    den = prod(rise(u, j) for u in (1, p + 2, p + Q(5, 2), 2 * p + 2 * m + 8))
    return prefactor(p, m) * y * Q(num, den)


def rep(p, m):
    U = p + m + 4
    P = (
        prefactor(p, m)
        * Q(rise(Q(3, 2), m), 8)
        * Q(rise(U, U), (p + 2) * (p + 3) * factorial(p - 1) * rise(p + Q(5, 2), m + 2))
    )

    def num(t):
        return rise(t - p + 1, p - 1)

    def a(t, omit=None):
        return Q(
            num(t) * (t + 2) * (t + 3),
            prod(t + k for k in range(m + 4, 2 * U - p) if k != omit),
        )

    def b(t, omit=None):
        return Q(
            -num(t) * factorial(m + 2),
            prod(t + k for k in [1] + list(range(4, 2 * U - p)) if k != omit),
        )

    for t in range(p, p + 8):
        beta = Q(factorial(t), rise(Q(3, 2), t + 1))
        assert P * (a(t) * beta + b(t)) == raw(p, m, t) > 0
    x, y = -Q(2, 3) * a(0) - b(0), Q()
    for j in [1] + list(range(4, 2 * U - p)):
        A = a(-j, j) if j >= m + 4 else Q()
        B = b(-j, j)
        s, d = S(j)
        x += A * s - B * harmonic(j - 1)
        y += A * d
    if m == 0:
        assert (x * P, y * P) == residues(p)
    return x * P * terminal(p, 2 + m), y * P * terminal(p, 2 + m)


def test():
    digest = sha256()
    rows = []
    count = 0
    for p in range(2, 21, 2):
        seq = []
        for m in range(25):
            x, y = rep(p, m)
            r = terminal(p + 2, m)
            assert r > 0 and y > 0
            assert x + y * PI2[0] > 0
            digest.update(f"{p} {m} {r} {x} {y}\n".encode())
            seq.append((x, y))
            count += 1
            if p in [2, 4] and m <= 3:
                rows.append(dict(h=p + 2, power=m, fixed=str(r), turn=[str(x), str(y)]))
        # Alternating forward differences integrate powers times
        # nonnegative powers of one minus the terminal area.
        while seq:
            assert all(x + y * (PI2[0] if y >= 0 else PI2[1]) > 0 for x, y in seq)
            seq = [(x - z, y - w) for (x, y), (z, w) in zip(seq, seq[1:])]
    return dict(
        tests=count,
        angular_comparisons=count * 8,
        sha256=digest.hexdigest(),
        values=rows,
    )


if __name__ == "__main__":
    print(json.dumps(test(), indent=2))
