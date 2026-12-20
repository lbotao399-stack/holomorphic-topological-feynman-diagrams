"""Exact Miura coefficients and Wick products of the three separated M5 currents."""

from collections import defaultdict
from functools import cache
from math import factorial

from sympy import Rational, cancel, expand, factor, symbols

level, shift = symbols("kappa D")
currents = [[symbols(f"j{i}_{j}") for j in range(8)] for i in range(2)]
labels = {e: (i, j) for i, row in enumerate(currents) for j, e in enumerate(row)}
j1, j2 = (row[0] for row in currents)
j3 = -j1 - j2


def derivative(p, n=1):
    for _ in range(n):
        p = expand(p)
        p = sum(
            p.diff(e) * currents[i][r + 1]
            for e in p.free_symbols
            if e in labels
            for i, r in (labels[e],)
        )
    return expand(p)


def monomials(p):
    for term in expand(p).as_ordered_terms():
        jets = []
        for letter, n in term.as_powers_dict().items():
            if letter in labels:
                jets.extend([labels[letter]] * int(n))
                term /= letter**n
        yield term, tuple(sorted(jets))


@cache
def pairs(left, right):
    """All partial matchings, including the uncontracted and repeated letters."""
    if not left:
        return ((0, (), right, 1),)
    x = left[0]
    out = defaultdict(int)
    for power, a, b, coeff in pairs(left[1:], right):
        out[power, (x,) + a, b] += coeff
    for k, y in enumerate(right):
        i, r = x
        h, s = y
        # Project out the centre. Each derivative on the first slot changes sign.
        value = (
            level
            * ((i == h and 1 or 0) - Rational(1, 3))
            * (-1) ** r
            * factorial(1 + r + s)
        )
        for power, a, b, coeff in pairs(left[1:], right[:k] + right[k + 1 :]):
            out[power + 2 + r + s, a, b] += value * coeff
    return tuple((*key, c) for key, c in out.items())


@cache
def jet_product(letters, n):
    value = 1
    for i, r in letters:
        value *= currents[i][r]
    if n and not letters:
        return 0
    return derivative(value, n) / factorial(n)


def wick(lhs, rhs, minimum=1):
    poly = defaultdict(int)
    for u, left in monomials(lhs):
        for v, right in monomials(rhs):
            for pole, a, b, c in pairs(left, right):
                for j in range(pole - minimum + 1):
                    if j and not a:
                        break
                    poly[pole - j] += u * v * c * jet_product(a, j) * jet_product(b, 0)
    return {n: expand(value) for n, value in poly.items() if expand(value) != 0}


def miura():
    # Coefficients at powers of D*partial, ordered from the right.
    coefficients = [1]
    for j in (j3, j2, j1):
        nxt = [0] * (len(coefficients) + 1)
        for k, value in enumerate(coefficients):
            nxt[k + 1] += value
            nxt[k] += j * value + shift * derivative(value)
        coefficients = nxt
    u3, u2, u1, u0 = coefficients
    assert expand(u0 - 1) == expand(u1) == 0
    return -expand(u2) / level, expand(u3 - shift * derivative(u2) / 2)


def same(x, y):
    assert cancel(x - y) == 0, factor(x - y)


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    stress, w = miura()
    c = 2 - 24 * shift**2 / level
    tt = wick(stress, stress, 0)
    assert set(tt) == {0, 1, 2, 4}
    same(tt[4], c / 2)
    same(tt[2], 2 * stress)
    same(tt[1], derivative(stress))
    tw = wick(stress, w)
    assert set(tw) == {1, 2}
    same(tw[2], 3 * w)
    same(tw[1], derivative(w))
    print("TT, TW exact, c =", c)
    result = wick(w, w)
    assert set(result) == {1, 2, 3, 4, 6}
    strength = level**3 * (22 + 5 * c) / 48
    composite = tt[0] - Rational(3, 10) * derivative(stress, 2)
    same(result[6], strength * c / 3)
    same(result[4], 2 * strength * stress)
    same(result[3], strength * derivative(stress))
    same(
        result[2],
        strength * Rational(3, 10) * derivative(stress, 2)
        + 2 * level**3 * composite / 3,
    )
    same(
        result[1],
        strength * derivative(stress, 3) / 15 + level**3 * derivative(composite) / 3,
    )
    print("WW exact poles", sorted(result, reverse=True))
    print("sixth", factor(result[6]))
    print("fourth / T", factor(result[4] / stress))
    print("second / :J1^4:", factor(result[2].coeff(j1, 4)))
    # The normal product is the finite part, not multiplication of its coefficients.
    assert cancel(tt[0] - stress**2) != 0
    tlam = wick(stress, composite)
    assert set(tlam) == {1, 2, 4}
    same(tlam[1], derivative(composite))
    same(tlam[2], 4 * composite)
    same(tlam[4], (22 + 5 * c) * stress / 5)
    print("T Lambda fourth / T = (22+5c)/5")
    # Do not divide by the zero leading norm.
    for x, y in [(3, -5), (5, -3)]:
        at = {level: -x * y, shift: -(x + y)}
        same(c.subs(at), -Rational(22, 5))
        for n in (6, 4, 3):
            same(result[n].subs(at), 0)
        same(result[2].subs(at), Rational(2, 3) * (-x * y) ** 3 * composite.subs(at))
        assert w.subs(at) != 0 and result[2].subs(at) != 0
        print(
            "weights",
            x,
            y,
            "poles 6,4,3 vanish; pole 2 / Lambda",
            2 * (-x * y) ** 3 // 3,
        )
    for x, y in [(3, -4), (4, -3)]:
        at = {level: -x * y, shift: -(x + y)}
        same(c.subs(at), 0)
        same(result[6].subs(at), 0)
        assert result[4].subs(at) != 0
    print("weights 3,-4 and 4,-3: sixth vanishes, fourth nonzero")


if __name__ == "__main__":
    check()
