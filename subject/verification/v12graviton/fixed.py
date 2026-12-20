"""Independent audit of the projected fixed-rank contact coefficient."""

from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

from colour import commutator, dual, mul, plus, trace, unit
from odd import beta, gamma, integral, times, wedge


# Order of variables: p+,p-,q+,q-,h1,h2,u,v,r2,r4.
# p,q are emitted ghost momenta, h1,h2 are the two scalar momenta.
def term(coeff, *ids):
    return (tuple(ids.count(i) for i in range(10)), coeff)


def append(poly, factors, bound):
    out = defaultdict(int)
    for powers, val in poly.items():
        for inc, sign in factors:
            k = tuple(x + y for x, y in zip(powers, inc))
            if all(x <= y for x, y in zip(k, bound)):
                out[k] += val * sign
    return {k: v for k, v in out.items() if v}


def spatial(r, s, *, cross=True, reverse=False, both=True):
    bound = (r + 1, s, r + 1, s, 1, 1)
    a = [term(1, 0, 4), term(1, 0, 5)]
    b = [term(1, 2, 4), term(1, 2, 5)]
    if cross:
        a.extend([term(1, 0, 7, 3), term(-1, 1, 7, 2)])
        b.extend([term(1, 2, 6, 1), term(-1, 3, 6, 0)])
    poly = append(append({(0,) * 10: 1}, a, bound), b, bound)
    for direction, count in enumerate((2 * r, 2 * s)):
        factors = []
        # Differentiate both spectators, then both contracted letters.
        # Every term is added by its own labelled slot, before simplification.
        if direction:
            factors.extend((term(1, 4), term(1, 5)))
        for j in range(2):
            factors.append(term(1, 6 + j, 2 * j + direction))
            sign = 1 if reverse else -1
            for i in range(2):
                factors.append(term(sign, 8 + j, 6 + i, 2 * i + direction))
            if direction and both:
                factors.extend((term(sign, 8 + j, 4), term(sign, 8 + j, 5)))
        for _ in range(count):
            poly = append(poly, factors, bound)
    total = 0
    for word, coeff in poly.items():
        assert word[:6] == bound
        u, v, a, b = word[6:]
        total += Q(
            coeff * factorial(a) * factorial(b),
            (u + 1) * (v + 1) * factorial(a + b + 3),
        )
    return total


def J(r, s):
    return Q(
        12 * comb(2 * r, r) * comb(2 * s, s) * (s + 1),
        (r + 1) * (r + s + 1) * (2 * r + 2 * s + 2) * (2 * r + 2 * s + 3),
    )


def odd():
    # Left beta_1 insertion from the theta_3 coefficient carries an extra minus.
    a = (0, 1, 2)
    p = (3, 4, 5)
    q = (6, 7, 8)
    f = (9, 10, 11)
    old = integral(a, times(wedge(12), beta(a, f, times(-1, wedge(f[0]))), gamma(a, 0)))
    assert old == wedge(12)
    pair = beta(p, f, beta(q, f, times(-1, wedge(f[0], f[1]))))
    out = {}
    for order in (0, 1):
        for left, right in ((13, 14), (14, 13)):
            word = times(
                wedge(left, right), pair, gamma(p, order), gamma(q, 1 - order), old
            )
            out[order, left - 13, right - 13] = integral(p, integral(q, word)).get(
                (12, 13, 14), 0
            )
    return out


def ordered_hessian(h, a, b):
    return 4 * trace(
        mul(plus(mul(mul(h, h), a), mul(mul(h, a), h), mul(mul(a, h), h)), b)
    )


def colours(n):
    pairs = list(dual(n))
    X, Y = base = unit(0, 1), unit(1, 0)
    H = commutator(X, Y)

    def branch(ghost, i, leg):
        # New left colour leg on first slot, old base scalar on second.
        return sum(
            2 * trace(mul(ghost, commutator(leg, v))) * trace(mul(base[i], w))
            for v, w in pairs
        )

    direct = [
        sum(
            2 * trace(mul(G, commutator(v, u))) * trace(mul(Y, w)) * trace(mul(X, t))
            for v, w in pairs
            for u, t in pairs
        )
        for G in [H, X, Y]
    ]
    assert direct == [-1, 0, 0]
    # One-loop i (ig) / i = i g. Combined with direct -1 this gives -i.
    answer = {}
    for (order, i, j), sign in odd().items():
        # Two-loop (ig)^2 / i^2 = g^2. Each order carries the 1/2!.
        result = Q()
        for u, v in pairs:
            for w, t in pairs:
                result += (
                    branch(base[i], order, u)
                    * branch(base[j], 1 - order, w)
                    * ordered_hessian(H, v, t)
                )
        answer[order, i, j] = result * sign / 2
    assert sorted(answer.values()) == [0, 0, 3, 3], answer
    return answer


def main():
    for n in (2, 3, 4):
        print(n, colours(n))
    labels = [(d - s, s) for d in range(9) for s in range(d, -1, -1)]
    for j, (r, s) in enumerate(labels):
        assert 6 * spatial(r, s) == J(r, s)
        if r + s <= 4:
            if s:
                assert 6 * spatial(r, s, cross=False) != J(r, s)
                assert 6 * spatial(r, s, both=False) != J(r, s)
            if r + s:
                assert 6 * spatial(r, s, reverse=True) != J(r, s)
        # Distinct labels at or after this stage cannot have this average.
        assert [
            (x, y)
            for x, y in product(labels[j:], repeat=2)
            if x[0] + y[0] == 2 * r and x[1] + y[1] == 2 * s
        ] == [((r, s), (r, s))]
    print("raw transfers agree", len(labels))
    total = 1
    for k in range(1, 10):
        if k > 1:
            total *= J(*labels[k - 2])
        print(
            "m",
            k + 1,
            "in units of -i (g/(32pi^2))^(2m-3)",
            2 * k * factorial(k) ** 2 * total,
        )


if __name__ == "__main__":
    main()
