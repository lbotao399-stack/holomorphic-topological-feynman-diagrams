"""Check the polarized binary bracket identities for arbitrary exponents."""

from sympy import Integer, Rational, cancel, symbols

i, j, r, s, l, m = symbols("i j r s l m")
V = "V", 0
U = "U", 0
T = "T", l
W = "W", m


def C(k):
    return "C", k


def linear(X, a, b):
    return 1 - a + 2 * b if X == U else b


def shift(X):
    k, n = X
    return {"U": (1, 0), "T": (n, -1), "V": (-2, 0), "W": (n, -1), "C": (n - 1, 0)}[k]


def ordered(X, a, b, c, d):
    # Coefficient in the potential variation before reversing the two inputs.
    typ, n = X
    if typ == "V":
        return -c * (a * (d + 1) - b * (c - 1)) / (d + Integer(1))
    if typ == "W":
        return d
    h = (1 + Rational(3, n + 1) * c) / (d + 1) - 3
    return Rational(n, 2) + h * (a * (d + 1) - b * (c + n))


def polar(X, a, b, c, d):
    return ordered(X, a, b, c, d) + ordered(X, c, d, a, b)


def bracket(X, Y, b, d):
    u, v = shift(X)
    h, k = shift(Y)
    ans = linear(X, i + j + h, b + d + k) * polar(Y, i, b, j, d)
    if b != 0 or X == U:
        ans -= linear(X, i, b) * polar(Y, i + u, b + v, j, d)
    if d != 0 or X == U:
        ans -= linear(X, j, d) * polar(Y, i, b, j + u, d + v)
    return ans


def test(X, Y, Z, scale):
    if scale != 0:
        assert shift(Z) == tuple(a + b for a, b in zip(shift(X), shift(Y)))
    for b in [0, r]:
        for d in [0, s]:
            ans = bracket(X, Y, b, d)
            if scale != 0:
                ans -= scale * polar(Z, i, b, j, d)
            if X == T:
                for a, e, f in [(i, b, d), (j, d, b)]:
                    if e != 0:
                        continue
                    if Y == V:
                        ans -= (a + l) * (a + l - 1) * f
                    if Y[0] == "C":
                        n = Y[1]
                        ans += (a + l + n) * (1 + 3 * (a + l) / (n + 1)) * f
            assert cancel(ans) == 0, (X, Y, b, d, cancel(ans))


if __name__ == "__main__":
    test(U, V, C(0), -1)
    test(U, C(0), C(1), 4)
    test(U, C(1), C(2), Rational(3, 2))
    test(U, C(2), None, 0)
    test(U, W, ("W", m + 1), -m - 3)
    test(T, V, ("W", l - 2), -l * (l - 1))
    test(T, W, None, 0)
    for n in range(3):
        test(T, C(n), ("W", l + n - 1), 3 * (l + n) * (l + n + 1) / (n + 1))
    print("10 bracket families, all 4 vanishing patterns of t exponents")
    for a in range(4):
        assert polar(V, 0, 1, a, 3 - a) == Rational(a * (a - 1), 4 - a)
    print("V on the f pole checked")
