"""Independent component, trace and normal endpoint checks at positive even H."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


def pairing(c, d):
    """Quartic or higher binary pairing, coefficients ordered by powers of y."""
    H = len(c) - 1
    return sum(
        Q((-1) ** j * a * b, comb(H, j))
        for j, (a, b) in enumerate(zip(c, reversed(d), strict=True))
    )


def power(u, H):
    x, y = u
    return [comb(H, k) * x ** (H - k) * y**k for k in range(H + 1)]


def times(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def open_tree(points, H, sigma):
    m = H // 2
    powers = [[power(u, k) for k in range(H + 1)] for u in points]
    traces = [
        [sum(row) for row in zip(*[z[k] for z in powers], strict=True)]
        for k in range(H + 1)
    ]
    result = Q(0)
    for local in powers:
        grad = [0] * (H + 1)
        for j in range(m + 1):
            weight = (-1) ** j * comb(H + 1, j) * sigma[j]
            for k in (j, H + 1 - j):
                if k:
                    poly = times(local[k - 1], traces[H + 1 - k])
                    grad = [
                        x + weight * Q(k, H + 1) * y
                        for x, y in zip(grad, poly, strict=True)
                    ]
        result += pairing(grad, grad) / 2
    return result


def minor(x, y):
    return x[0] * y[1] - x[1] * y[0]


def closed(points, H, sigma):
    # Keep repeats. A sector of length zero carries an empty trace.
    zero = Q(0)
    bare = zero
    marked = zero
    terms = 0
    for x, y, z in product(points, repeat=3):
        a, b, c = minor(y, z), minor(z, x), minor(x, y)
        bare += Q((a + b + c) ** H, 6)
        for i in range(H + 1):
            for j in range(H - i + 1):
                k = H - i - j
                right = prod((1 + sigma[H - u]) / 2 for u in (i, j, k))
                left = prod((-1 + sigma[H - u]) / 2 for u in (i, j, k))
                multi = comb(H, i) * comb(H - i, j)
                marked += Q(4 * multi * a**i * b**j * c**k, 6) * (right - left)
                terms += 1
    return bare, marked, terms


def sigma_list(H, low):
    return low + [-a for a in reversed(low[1:])]


def check():
    points = [(1, 2), (-2, 3), (3, 0), (0, 4)]
    total = 0
    for H in range(2, 15, 2):
        m = H // 2
        for low in (
            [Q(1)] * (m + 1),
            [Q(1)] + [Q(0)] * m,
            [Q(5, 3)] + [Q((-1) ** j * (2 * j + 3), j + 2) for j in range(m)],
        ):
            s = sigma_list(H, low)
            bare, marked, count = closed(points, H, s)
            assert bare + open_tree(points, H, s) == marked
            total += count
        surviving = []
        for i in range(m):
            for j in range(m):
                k = H - i - j
                if 0 <= k < m:
                    surviving.append((i, j, k))
        assert bool(surviving) == (H >= 6)
        print("H", H, "fully one-sided ordered powers", len(surviving))
    print("three independent choices per dimension, ordered terms", total)
    H = 6
    bare, marked, _ = closed([(1, 0), (0, 1), (-1, -1)], H, sigma_list(H, [Q(1)] * 4))
    assert marked == 4 * factorial(6) // 2**3 == 360
    print("H 6 test: bare", bare, "marked", marked)
    for N in (2, 3, 4):
        pts = points[:N]
        for n in (-3, 0, 5):
            for level in (Q(2 * n + N, 2), Q(n), Q(n + N)):
                for s in (Q(0), Q(1), Q(2, 3)):
                    flux = sigma_list(4, [Q(2 * n + N, N), s, Q(-3, 5)])
                    contact = sigma_list(4, [2 * level / N, s, Q(-3, 5)])
                    residual = open_tree(pts, 4, contact) - open_tree(pts, 4, flux)
                    expected = 4 * s * (Q(2 * n + N, 2) - level)
                    expected *= sum(
                        minor(x, y) ** 4
                        for i, x in enumerate(pts)
                        for y in pts[i + 1 :]
                    )
                    assert residual == expected
    print("81 wall level tests including vanishing central exchange")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("checks require assertions")
    check()
