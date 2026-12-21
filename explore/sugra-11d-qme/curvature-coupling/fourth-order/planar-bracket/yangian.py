"""Check the projected K=1 Yangian bracket over Q, modulo sigma_3**3.

python3 -IS yangian.py
Keys (a,b,w) encode sigma_2**a sigma_3**b times a word of (x,y) exponents.
The first calculation uses ordered words and averages over permutations.
The second keeps symmetric products and uses the double commutator identity.
"""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import permutations
from math import comb, factorial, perm


def clean(t):
    return {key: value for key, value in t.items() if value}


def add(out, terms, c=1, a=0, b=0, left=(), right=()):
    for (i, j, w), v in terms.items():
        if j + b <= 2:
            out[i + a, j + b, left + w + right] += v * c


@cache
def pairing(x, y, d):
    """Coefficient of the d-th Poisson bidifferential on two monomials."""
    p, q = x
    r, s = y
    return sum(
        (-1) ** j
        * comb(d, j)
        * perm(p, d - j)
        * perm(q, j)
        * perm(r, j)
        * perm(s, d - j)
        for j in range(d + 1)
    )


def output(x, y, d):
    return (x[0] + y[0] - d, x[1] + y[1] - d)


@cache
def moyal(x, y):
    terms = {}
    for d in range(1, min(sum(x), sum(y)) + 1, 2):
        c = pairing(x, y, d)
        if c:
            terms[(d - 1) // 2, 0, (output(x, y, d),)] = F(
                c, 2 ** (d - 1) * factorial(d)
            )
    return terms


def seed(n):
    # Gaiotto and Rapcak (2.2) in arXiv:2012.04118v1.
    out = {
        (0, 0, ((2, n - 1),)): 3 * n,
        (1, 0, ((0, n - 3),)): F(n * (n - 1) * (n - 2), 4),
    }
    for k in range(n - 2):
        out[0, 1, ((0, k), (0, n - 3 - k))] = F(3 * (k + 1) * (n - k - 2), 2)
    return out


def sl2(out, terms, raising, c):
    for (i, j, w), v in terms.items():
        for k, (p, q) in enumerate(w):
            z = 2 * (q if raising else -p)
            if z:
                u = (p + 1, q - 1) if raising else (p - 1, q + 1)
                out[i, j, w[:k] + (u,) + w[k + 1 :]] += c * z * v


def ordered_ad(out, x, terms, c):
    for (i, j, w), v in terms.items():
        for k, y in enumerate(w):
            add(out, ordered(x, y), c * v, i, j, w[:k], w[k + 1 :])


@cache
def ordered(x, y):
    p, q = x
    r, s = y
    m, n = p + q, r + s
    out = Counter()
    if m <= 2 or n <= 2:
        z = p * s - q * r
        if z:
            out[0, 0, ((p + r - 1, q + s - 1),)] = z
    elif m > n:
        add(out, ordered(y, x), -1)
    elif q:
        sl2(out, ordered((p + 1, q - 1), y), False, F(-1, 2 * (p + 1)))
        if r:
            add(out, ordered((p + 1, q - 1), (r - 1, s + 1)), F(-r, p + 1))
    elif r:
        sl2(out, ordered(x, (r - 1, s + 1)), True, F(1, 2 * (s + 1)))
    elif m == 3:
        return seed(n)
    else:
        t, u = (3, 0), (m - 2, 1)
        ordered_ad(out, t, ordered(u, y), F(1, 3))
        ordered_ad(out, u, ordered(t, y), F(-1, 3))
    out = clean(out)
    for a, b, w in out:
        assert len(w) == 1 + b
        assert tuple(map(sum, zip(*w))) == output(x, y, 1 + 2 * a + 2 * b)
        assert b != 1 or out[a, b, w] == out[a, b, w[::-1]]
    return out


@cache
def linear(w, budget):
    # Subtract the symmetrized word by adjacent transpositions.
    if len(w) == 1:
        return {(0, 0, w): 1}
    out = Counter()
    for permutation in permutations(range(len(w))):
        order = list(range(len(w)))
        for k, i in enumerate(permutation):
            t = order.index(i)
            while t > k:
                z = tuple(w[j] for j in order)
                for (a, b, u), v in ordered(z[t - 1], z[t]).items():
                    if b <= budget:
                        add(
                            out,
                            linear(z[: t - 1] + u + z[t + 1 :], budget - b),
                            F(v, factorial(len(w))),
                            a,
                            b,
                        )
                order[t - 1], order[t] = order[t], order[t - 1]
                t -= 1
    return clean(out)


def first_method(x, y):
    out = Counter()
    for (a, b, w), v in ordered(x, y).items():
        add(out, linear(w, 2 - b), v, a, b)
        if b == 1:
            out[a, b, tuple(sorted(w))] += v
    return clean(out)


def symmetric_ad(out, x, terms, c):
    # Symmetrized cubic words can never return to length one at this order.
    for (a, b, w), v in terms.items():
        if len(w) == 1:
            add(out, symmetric(x, w[0]), v * c, a, b)
            continue
        assert b == 1 and len(w) == 2
        for y, z in permutations(w):
            for (i, j, u), h in symmetric(x, y).items():
                if j == 0:
                    out[a + i, 1, tuple(sorted(u + (z,)))] += v * c * h
                elif j == 1:
                    # Sym_2(Sym_2(f,g),z) minus Sym_3(f,g,z).
                    for f, g in permutations(u):
                        for (l, _, t), k in moyal(g, z).items():
                            add(out, moyal(f, t[0]), F(v * c * h * k, 12), a + i + l, 2)


@cache
def symmetric(x, y):
    p, q = x
    r, s = y
    m, n = p + q, r + s
    out = Counter()
    if m <= 2 or n <= 2:
        return moyal(x, y)
    if m > n:
        add(out, symmetric(y, x), -1)
    elif r:
        # Use raising first, unlike the ordered-word calculation.
        sl2(out, symmetric(x, (r - 1, s + 1)), True, F(1, 2 * (s + 1)))
        if q:
            add(out, symmetric((p + 1, q - 1), (r - 1, s + 1)), F(-q, s + 1))
    elif q:
        sl2(out, symmetric((p + 1, q - 1), y), False, F(-1, 2 * (p + 1)))
    elif m == 3:
        add(out, seed(n))
    else:
        t, u = (m - 1, 0), (2, 1)
        symmetric_ad(out, t, symmetric(u, y), F(1, m - 1))
        symmetric_ad(out, u, symmetric(t, y), F(-1, m - 1))
    canonical = Counter()
    for (a, b, w), v in out.items():
        canonical[a, b, tuple(sorted(w))] += v
    result = clean(canonical)
    assert {k: v for k, v in result.items() if k[1] == 0} == moyal(x, y)
    return result


def project(words, d):
    if d == 0:
        return {k: v for k, v in words.items() if len(k[2]) == 1}
    out = Counter()
    for (a, b, w), v in words.items():
        if len(w) == 2:
            assert b == 1
            c = pairing(*w, d)
            if c:
                out[a + (d - 4) // 2, 2, (output(*w, d),)] += v * c
    return clean(out)


def verify(x, y):
    words = first_method(x, y)
    assert words == symmetric(x, y), (x, y)
    return {d: project(words, d) for d in (0, 4, 6)}


def simplex_moment(j, a, b, c, d):
    # Integral of u^a v^b (1-u)^c (1-v)^d against the j-th kernel
    # in (1), symmetrized under (u,v) -> (1-u,1-v).
    value = F(0)
    for i in range(j + 1):
        l, r = 2 * i + 1, 2 * (j - i) + 1
        for p, q, s, t in [(a, b, c, d), (c, d, a, b)]:
            # Coordinates u and 1-v. Expand v^q and (1-u)^s.
            for h in range(q + 1):
                for k in range(s + 1):
                    x, y = l + p + k, r + t + h
                    value += F(
                        (-1) ** (h + k)
                        * comb(q, h)
                        * comb(s, k)
                        * factorial(x)
                        * factorial(y),
                        factorial(l) * factorial(r) * factorial(x + y + 2),
                    )
    return value / (2 * 4**j)


def integral_tests():
    total = 0
    for m, n in [(d, d) for d in (3, 5, 7, 9)] + [(d, d + 1) for d in range(3, 11)]:
        words = ordered((m, 0), (0, n))
        for j in range((min(m, n) - 3) // 2 + 1):
            x, y = m - 3 - 2 * j, n - 3 - 2 * j
            for a in range(x + 1):
                for b in range(y + 1):
                    c, d = x - a, y - b
                    actual = words.get((j, 1, ((a, b), (c, d))), 0)
                    expected = simplex_moment(j, a, b, c, d) * F(
                        factorial(m) * factorial(n),
                        factorial(a) * factorial(b) * factorial(c) * factorial(d),
                    )
                    assert actual == expected, (m, n, j, a, b, c, d, actual, expected)
                    total += 1
            if x == y:
                actual = sum(
                    v * pairing(*w, x)
                    for (i, b, w), v in words.items()
                    if i == j and b == 1
                )
                assert F(actual, factorial(m) ** 2) == F(
                    (j + 1) * factorial(x), 4**j * factorial(x + 2 * j + 4)
                )
    print("Quadratic coefficients checked against the triangle integral", total)


def main():
    assert __debug__, "Run without -O to enable the checks"
    integral_tests()
    coefficients = {}
    print("k  sigma2 power  sigma3 power  PBW  u  v")
    for k in range(5):
        d = 2 * k + 1
        results = verify((d, 0), (0, d))
        for b in (0, 2):
            a = k - 3 * (b // 2)
            if a < 0:
                continue
            row = tuple(
                F(terms.get((a, b, ((0, 0),)), 0), factorial(d) ** 2)
                for terms in results.values()
            )
            coefficients[a, b] = row
            print(k, a, b, *row)
    for a in range(5):
        assert coefficients[a, 0] == (F(1, 4**a * factorial(2 * a + 1)), 0, 0)
    assert coefficients[0, 2] == (F(1, 7257600), F(1, 1680), 0)
    assert coefficients[1, 2] == (F(61, 36578304000), F(1, 302400), F(1, 5040))
    count = 0
    for m in range(3, 11):
        n = m + 1
        for x, y in [
            ((m, 0), (0, n)),
            ((m - 1, 1), (2, n - 2)),
            ((1, m - 1), (n - 1, 1)),
        ]:
            results = verify(x, y)
            for pos, terms in enumerate(results.values()):
                expected = {}
                for (a, b), row in coefficients.items():
                    d = 1 + 2 * a + 3 * b
                    c = pairing(x, y, d) * row[pos]
                    if c:
                        expected[a, b, (output(x, y, d),)] = c
                assert terms == expected, (x, y, terms, expected)
            count += 1
    print("Noncentral comparisons, including mixed modes", count)
    for m in range(4, 11):
        for i in (3, m - 1):
            assert ordered((i, 0), (m + 1 - i, 1)) == {(0, 0, ((m, 0),)): i}
    h3, h4 = coefficients[0, 2], coefficients[1, 2]
    u = (F(-323, 675675) / (-1536) - h3[0]) / h3[1]
    assert u == F(1, comb(14, 7))
    print("Unshifted cubic-trace coefficients", -1536 * h3[0], -1536 * 24 * h4[0])
    print("Ratio with independently rescaled sigma3", 24 * h4[0] / h3[0])
    print("u fitting the heat coefficient", u)
    print(
        "Shifted cubic-trace coefficients",
        -1536 * (h3[0] + u * h3[1]),
        -1536 * 24 * (h4[0] + u * h4[1]),
        "-",
        1536 * 24 * h4[2],
        "v",
    )

    # Independently integrated bulk response, in the conventions of marked.py.
    heat4 = F(-6200209, 45831035250)
    ratio = heat4 / F(-323, 675675)
    assert ratio == F(6200209, 21909090) != 24 * h4[0] / h3[0]
    v = (heat4 / (-1536 * 24) - h4[0] - u * h4[1]) / h4[2]
    assert v == F(2089, 399072960)
    print("Heat ratio", ratio, "v from marked integrals", v)


if __name__ == "__main__":
    main()
