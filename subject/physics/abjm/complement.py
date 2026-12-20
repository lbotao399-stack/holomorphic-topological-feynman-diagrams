"""Direct two-node Bethe equations and full logarithmic Hessians at split points."""

from fractions import Fraction
from itertools import combinations
from math import prod

from sympy import cancel, symbols


def determinant(rows, p):
    M = [list(v) for v in rows]
    n = len(M)
    total = 1
    for i in range(n):
        j = next((j for j in range(i, n) if M[j][i] % p), None)
        if j is None:
            return 0
        if i != j:
            M[i], M[j] = M[j], M[i]
            total = -total
        total = total * M[i][i] % p
        inv = pow(M[i][i], -1, p)
        for j in range(i + 1, n):
            m = M[j][i] * inv % p
            M[j] = [(u - m * v) % p for u, v in zip(M[j], M[i])]
    return total


def jacobian(p, X, Y, first, second, arrows, reverse):
    # Direct differentiation with respect to all log(x_i),log(v_j).
    r = len(X)
    levels = [first] * r + [second] * len(Y)
    M = [
        [level * int(i == j) for j in range(len(levels))]
        for i, level in enumerate(levels)
    ]
    for i, x in enumerate(X):
        for j, v in enumerate(Y, r):
            d = (
                v
                * (
                    sum(pow(v - a * x, -1, p) for a in reverse)
                    - sum(pow(v - a * x, -1, p) for a in arrows)
                )
                % p
            )
            M[i][i] -= d
            M[i][j] += d
            M[j][i] += d
            M[j][j] -= d
    return determinant(M, p)


def equations(p, X, Y, first, second, arrows, reverse, xi):
    left = [pow(x, first, p) for x in X]
    right = [xi * pow(v, second, p) for v in Y]
    for i, x in enumerate(X):
        for j, v in enumerate(Y):
            t = (
                prod(v - a * x for a in reverse)
                * pow(prod(v - a * x for a in arrows), -1, p)
                % p
            )
            left[i] = left[i] * t % p
            right[j] = right[j] * pow(t, -1, p) % p
    return left, right


def weight(p, X, Y, first, second, arrows, xi1, xi2, det, m, eta):
    def monomial(u, e):
        assert int(e) == e
        return pow(u, int(e), p)

    r, n = len(X), len(Y)
    Vand = prod(
        1 - v * pow(w, -1, p) for node in (X, Y) for v in node for w in node if w != v
    )
    bare = prod((v - a * x) for x in X for v in Y for a in arrows)
    bare *= pow(prod(x * v for x in X for v in Y), -1, p)
    val = pow(det * pow(Vand, -1, p) * bare, m, p)
    val *= monomial(prod(arrows), Fraction(-m * r * n, 2))
    for node, level, xi, shift in [
        (X, first, xi1, eta),
        (Y, second, xi2, eta + Fraction(m, 2)),
    ]:
        val *= monomial(prod(node), level * shift) * monomial(xi, len(node) * shift)
    return val % p


def check(p, r, k, a, b, c, xi):
    # All nonzero roots of the spectator polynomial are distinct here.
    X = [x for x in range(1, p) if pow(x, r, p) == 1]
    assert len(X) == r
    P = a * b % p
    d = P * pow(c, -1, p) % p
    assert c * d % p == P

    def Q(v):
        return (
            pow(v, k, p) * prod((v - c * x) * (v - d * x) for x in X)
            - xi * prod((v - a * x) * (v - b * x) for x in X)
        ) % p

    full = [v for v in range(1, p) if Q(v) == 0]
    assert len(full) == k + 2 * r
    assert prod(full) % p == (-1) ** (k + 1) * xi * pow(P, r, p) * prod(X) ** 2 % p
    dual_xi = pow(xi, -1, p)
    result = {1: 0, -1: 0}
    sign_changes = 0
    for n in range(1, len(full)):
        for Y in combinations(full, n):
            comp = [v for v in full if v not in Y]
            # Use full cyclic orbits so a single xi1 can solve the first node.
            if any(v * x % p not in Y for v in Y for x in X):
                continue
            for h in (0, r, 2 * r):
                A = (p, X, Y, k + h, -k, (a, b), (c, d))
                B = (p, X, comp, h - k, k, (c, d), (a, b))
                left, right = equations(*A, xi)
                xi1 = pow(left[0], -1, p)
                dual_xi1 = xi1 * xi**2 * pow(P, -k, p) % p
                left2, right2 = equations(*B, dual_xi)
                assert all(t == 1 for t in right + right2)
                assert all(t * xi1 % p == 1 for t in left)
                assert all(t * dual_xi1 % p == 1 for t in left2)
                ja, jb = jacobian(*A), jacobian(*B)
                assert bool(ja) == bool(jb)
                if not ja:
                    continue
                signs = set()
                for m, eta in [
                    (1, Fraction(0)),
                    (1, Fraction(-1, 2)),
                    (2, Fraction(0)),
                    (2, Fraction(1, 2)),
                    (3, Fraction(-3, 2)),
                    (4, Fraction(1, 4)),
                ]:
                    shift = eta + Fraction(m, 2)
                    if any(
                        t.denominator != 1
                        for t in [r * eta, n * shift, (k + h) * eta, k * shift]
                    ):
                        continue
                    electric = weight(*A[:-1], xi1, xi, ja, m, eta)
                    dual = weight(*B[:-1], dual_xi1, dual_xi, jb, m, eta)
                    power = (n - r) * m - k * shift
                    sigma = (-1) ** (int(n * (len(comp) - 1) * m + (k + 1) * power) % 2)
                    assert electric and dual == sigma * electric % p
                    result[sigma] += 1
                    signs.add(sigma)
                sign_changes += len(signs) > 1
    assert result[1] + result[-1]
    print(
        "prime",
        p,
        "r,k",
        r,
        k,
        "weights (+,-)",
        result[1],
        result[-1],
        "root sets with both signs",
        sign_changes,
    )
    return result


def symbolic():
    a, b, c, x, u = symbols("a b c x u")
    d = a * b / c
    assert not cancel(
        prod(t * x - v * u for t in (c, d) for v in (a, b))
        - prod(t * x - v * u for t in (a, b) for v in (c, d))
    )
    r, n, k, m, eta = symbols("r n k m eta")
    j = 2 * r + k - n
    nu = eta + m / 2
    power = (n - r) * m - k * nu
    assert not cancel((j - r - k) * m + k * nu + power)
    assert not cancel(n * m + 2 * r * eta - (n + j) * nu - power)
    assert not cancel((n - j) * m - 2 * k * eta - 2 * power)
    print("Resultant and all residual monomial exponents passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    symbolic()
    counts = [
        check(*row)
        for row in (
            (43, 1, 4, 1, 2, 5, 10),
            (17, 1, 1, 1, 2, 3, 14),
            (19, 1, 3, 2, 3, 6, 17),
            (19, 2, 2, 1, 2, 3, 1),
            (29, 2, 4, 1, 3, 7, 9),
            (31, 3, 3, 1, 3, 6, 2),
            (73, 4, 4, 2, 7, 8, 37),
        )
    ]
    assert all(sum(c[s] for c in counts) > 0 for s in (-1, 1))
    print("Direct signed Jacobian comparisons", sum(sum(c.values()) for c in counts))
