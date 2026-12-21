"""Free-fermion signs and the relative cubic coefficient in arXiv:2110.14616v1."""

from itertools import combinations, permutations, product
from math import factorial

import sympy as sp


def rot(i, j):
    a = sp.zeros(4)
    a[i, j] = 1
    a[j, i] -= 1
    return a


def wick(i, j, k, l):
    word = (i, j, k, l)
    simple = sp.zeros(4)
    double = 0
    # Single pair moves the second contracted letter beside the first.
    for r, s in product(range(2), range(2, 4)):
        if word[r] != word[s]:
            continue
        sign = (-1) ** (s - r - 1)
        unpaired = tuple(index for pos, index in enumerate(word) if pos not in (r, s))
        simple += sign * rot(*unpaired)
        # For double pairs contract the first field first, avoiding overcounting.
        if r == 0 and unpaired[0] == unpaired[1]:
            double += sign
    return simple, double


def check_currents():
    count = 0
    for (i, j), (k, l) in product(combinations(range(4), 2), repeat=2):
        a, b = rot(i, j), rot(k, l)
        simple, double = wick(i, j, k, l)
        assert simple == a * b - b * a
        assert 2 * double == sp.trace(a * b)
        count += 1
    print("ordered fermion basis pairs", count, "double 12/12", wick(0, 1, 0, 1)[1])
    # Contour sign multiplies the descent. Expanding the first factor then
    # passing modulo exact differentials transfers a minus to the second.
    for sign in (-1, 1):
        beta_gamma, gamma_beta, fermion, descent = sign, -sign, sign, sign
        assert descent * beta_gamma == descent * fermion == 1
        vector = -2 * descent * beta_gamma * gamma_beta
        gauge = -2 * descent * fermion**2 * sp.Rational(1, 2)
        assert vector == -2 * gauge
        print("contour", sign, "vector", vector, "gauge", gauge)


def cubic():
    # Row i lists the momentum pairings with polarization i.
    # Zero diagonal and zero row sums are the only relations used.
    x, y, z = sp.symbols("x y z")
    a = sp.Matrix([[0, x, -x], [y, 0, -y], [z, -z, 0]])

    def term(i, j, k):
        return a[i, k] * a[j, k] * a[k, j]

    total = 0
    for p in permutations(range(3)):
        sign = (-1) ** sum(i > j for i, j in combinations(p, 2))
        assert sign * term(*p) == term(0, 1, 2)
        total += sign * term(*p)
    assert sp.cancel(total / term(0, 1, 2)) == 6
    assert (a[0, 2] - a[0, 1]) / 2 == a[0, 2]
    print("cubic polarization factors", 6, 1)


def coefficients():
    t = sp.Symbol("t")
    todd = sp.series(t / (1 - sp.exp(-t)) * (-t) / (1 - sp.exp(t)), t, 0, 3).removeO()
    ch = sp.series(sp.exp(t) + sp.exp(-t), t, 0, 3).removeO()
    ratio = sp.cancel(todd.coeff(t, 2) / ch.coeff(t, 2))
    assert ratio == -sp.Rational(1, 12)
    tr2, tr4, tr6 = sp.symbols("tr2 tr4 tr6")
    v = 32 + tr2 * t**2 / 2 + tr4 * t**4 / factorial(4) + tr6 * t**6 / factorial(6)
    adj = sp.expand((v**2 - v.subs(t, 2 * t)) / 2)
    assert factorial(4) * adj.coeff(t, 4) == 24 * tr4 + 3 * tr2**2
    assert factorial(6) * adj.coeff(t, 6) == 15 * tr2 * tr4
    for td2 in (-ratio, ratio):
        theta = td2 / (2 * factorial(4))
        b2 = theta * 24 * factorial(4) / 3
        b3 = theta * 3 * 2
        assert b2 == 32 * b3
        assert (6 * b2 == -2) == (td2 == ratio)
        print("Td2/ch2", td2, "mixed", theta, "b2", b2, "b3", b3, "ratio", 6 * b2)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_currents()
    cubic()
    coefficients()
