"""Direct checks of the two-body Laplacian for positive Hamiltonians in two variables."""

from fractions import Fraction as F
from itertools import combinations
from math import comb, factorial


def bracket(a, r, b, s):
    if not (0 <= r <= a and 0 <= s <= b):
        return F(0)
    return F((a + b - 2) * (a * s - b * r), a * b)


def adjoint(a, r, b, s):
    c = bracket(a, r, b, s)
    if not c:
        return c
    return c * F(comb(a, r) * comb(b, s), comb(a + b - 2, r + s - 1))


def falling(a, k):
    return factorial(a) // factorial(a - k)


def h_norm(m, j, s):
    return F(factorial(s) * falling(m + j - s + 1, s), falling(m, s) * falling(j, s))


def highest(s):
    return [(-1) ** i * comb(s, i) for i in range(s + 1)]


def check_blocks():
    count = 0
    for L in range(6, 19):
        for m in range(3, L - 2):
            j = L - m
            for s in range(min(m, j) + 1):
                v = highest(s)
                assert sum(
                    F(c * c, comb(m, i) * comb(j, s - i)) for i, c in enumerate(v)
                ) == h_norm(m, j, s)
                for p in range(max(3, s), L - max(3, s) + 1):
                    k = L - p
                    # Bracket channel, including its factor one half on ordered tensors.
                    w = [F(0)] * (s + 1)
                    for i, c in enumerate(v):
                        b = bracket(m, i, j, s - i)
                        for r in range(s + 1):
                            w[r] += c * b * adjoint(p, r, k, s - r) / 2
                    coef = F(L * (L - 2) ** 2, 2 * m * j) if s == 1 else 0
                    assert w == [coef * c for c in v]
                    if p >= m:
                        continue
                    q = m - p + 2
                    w = [F(0)] * (s + 1)
                    for i, c in enumerate(v):
                        for r in range(s + 1):
                            # The first output has degree p, complementary to q in the split.
                            a = i + 1 - r
                            w[r] += c * adjoint(q, a, p, r) * bracket(q, a, j, s - i)
                    raw = F(m * k * falling(p, s), q * falling(m, s)) * (
                        1 - F(q * s * (L - s + 1), p * j)
                    )
                    assert w == [raw * c for c in v]
                    square = raw**2 * h_norm(p, k, s) / h_norm(m, j, s)
                    rad = F(
                        falling(p, s) * falling(j, s), falling(m, s) * falling(k, s)
                    )
                    assert (
                        square
                        == F(m * k, q) ** 2
                        * rad
                        * (1 - F(q * s * (L - s + 1), p * j)) ** 2
                    )
                    count += 1
    print("Pair transitions and highest norms through total degree 18", count)


def norm(word):
    r = F(1)
    for m, i in word:
        r /= comb(m, i)
    return r


def add(out, word, value):
    if not value or len(set(word)) < len(word):
        return
    inv = sum(a > b for a, b in combinations(word, 2))
    key = tuple(sorted(word))
    out[key] = out.get(key, F(0)) + (-1) ** inv * value
    if not out[key]:
        del out[key]


def boundary(vec):
    out = {}
    for word, c in vec.items():
        for a, b in combinations(range(len(word)), 2):
            m, i = word[a]
            j, l = word[b]
            left = word[:a] + word[a + 1 : b] + word[b + 1 :]
            add(
                out,
                ((m + j - 2, i + l - 1),) + left,
                c * (-1) ** (a + b - 1) * bracket(m, i, j, l),
            )
    return out


def coboundary(vec):
    out = {}
    for word, c in vec.items():
        for n, (m, i) in enumerate(word):
            for p in range(3, m):
                q = m + 2 - p
                for r in range(p + 1):
                    a = i + 1 - r
                    w = word[:n] + ((q, a), (p, r)) + word[n + 1 :]
                    x = bracket(q, a, p, r)
                    if x:
                        add(out, w, c * (-1) ** n * x * norm(word) / norm(w) / 2)
    return out


def lap(word):
    out = boundary(coboundary({word: 1}))
    for w, x in coboundary(boundary({word: 1})).items():
        add(out, w, x)
    return out


def one(m):
    return sum(F(m * m, a) for a in range(3, m))


def pairs(word):
    out = {}
    add(out, word, sum(one(m) for m, i in word))
    for a, b in combinations(range(len(word)), 2):
        rem = word[:a] + word[a + 1 : b] + word[b + 1 :]
        m, i = word[a]
        j, l = word[b]
        sign = (-1) ** (a + b - 1)
        for p in range(3, m + j - 2):
            k = m + j - p
            for r in range(max(0, i + l - k), min(p, i + l) + 1):
                t = i + l - r
                x = sign * bracket(m, i, j, l) * adjoint(p, r, k, t) / 2
                add(out, ((p, r), (k, t)) + rem, x)
        for u, v, z, y, f in ((m, i, j, l, sign), (j, l, m, i, -sign)):
            for p in range(3, u):
                q = u - p + 2
                for r in range(p + 1):
                    t = v + 1 - r
                    x = f * adjoint(q, t, p, r) * bracket(q, t, z, y)
                    add(out, ((p, r), (q + z - 2, t + y - 1)) + rem, x)
    return out


def checks():
    count = 0
    for m in range(3, 15):
        for i in range(m + 1):
            w = ((m, i),)
            assert lap(w) == pairs(w)
            count += 1
    letters = [(3, 0), (3, 1), (3, 3), (4, 1), (4, 2), (5, 4), (6, 2), (7, 0)]
    for h in (2, 3, 4, 5):
        for w in combinations(letters, h):
            assert lap(w) == pairs(w)
            count += 1
    print("One-body and exterior Laplacian checks", count)
    # Upper bound by the odd partial sum of the alternating logarithm.
    assert 4 * sum(F((-1) ** (i - 1), i * 2**i) for i in range(1, 10)) - 1 < F(5, 8)
    print("4 log(3/2)-1 < 5/8")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    checks()
    check_blocks()
