"""Independent integer component tests for the 11D contact Ward calculation."""

from itertools import combinations, permutations, product
from math import factorial

axes = range(5)
pairs = list(combinations(axes, 2))


def volume(indices):
    if len(set(indices)) < 5:
        return 0
    return (-1) ** sum(i > j for i, j in combinations(indices, 2))


def form(pair, j, k):
    return int(pair == (j, k)) - int(pair == (k, j))


def test_odd_contact():
    full, half, wrong_sign = 0, 0, 0
    for f, p, i, j in product(pairs, axes, axes, axes):
        # The two orientations of a Wick contraction act on X X and γ γ.
        # For X X, momenta are p and -p and the exchange of X's has a minus.
        a = volume((i, *f, p, j))
        b = volume((j, *f, p, i))
        c = -form(f, j, i)
        d = -form(f, i, j)
        assert a + b == c + d == 0
        full += 2
        half += (a != 0) + (c != 0)
        wrong_sign += a - b != 0
    print(
        "Wick pairs",
        full,
        "one-orientation failures",
        half,
        "same-momentum failures",
        wrong_sign,
    )
    assert full == 2500 and half == 160 and wrong_sign == 60


def test_cubic():
    # g times the coefficient of X^j and two polarized forms.
    mixed, active = 0, 0
    for f, j, l, h in product(pairs, axes, pairs, pairs):
        a = sum(
            volume((i, *f, *l)) * form(h, i, j) + volume((i, *f, *h)) * form(l, i, j)
            for i in axes
        )
        b = sum(form(f, j, i) * volume((i, *l, *h)) for i in axes)
        assert a - b == 0
        mixed += 1
        active += a != 0
    print("mixed cubic", mixed, "nonzero cancellation", active)
    assert active > 0

    # Wave labelled t has X^dirs[t] and momentum p[t].
    # Assign p[0],p[1] two basis covectors, then conserve p[2].
    # A linear test covers all momenta. Polarize the three odd waves.
    cubic = divergence = 0
    for f, dirs, i, j in product(pairs, product(axes, repeat=3), axes, axes):

        def p(t, q, i=i, j=j):
            return (int(q == i), int(q == j), -int(q == i) - int(q == j))[t]

        # Twice D_f(1/2 X X F), and twice (div X) times 1/2 X X f.
        left, right = 0, 0
        for rst in permutations(range(3)):
            r, _s, t = rst
            sign = volume((*rst, 3, 4))
            a, b, c = (dirs[n] for n in rst)
            left -= sign * (p(t, a) * form(f, c, b) - p(t, b) * form(f, c, a))
            right += sign * p(r, a) * form(f, b, c)
        assert left + right == 0
        cubic += 1
        divergence += left != 0
    print("three vectors", cubic, "off-shell nonzero", divergence)
    assert divergence > 0


def test_orders():
    # For k <= 18 examine every multiset of lower positive insertion orders
    # including brackets. Count form powers by a separate affine convolution.
    def parts(order, maximum):
        if order == 0:
            yield ()
        for j in range(1, min(order, maximum) + 1):
            for rest in parts(order - j, j):
                yield (j, *rest)

    total = counts = 0
    for k in range(1, 19):
        for r in range(k // 3 + 1):
            n, e = 10 * r + 2, 12 * r + 1
            for positive in parts(k - 3 * r, k - 1):
                if len(positive) > n:
                    continue
                orders = positive + (0,) * (n - len(positive))
                d = sum(3 + 2 * j for j in orders) - 2 * e
                wgt = sum(10 * j - 5 for j in orders) + 5 * e + 20 * r
                assert (d, wgt) == (4 + 2 * k, 10 * k - 5)
                assert (d + 5, wgt - 10) == (9 + 2 * k, 10 * k - 15)
                carry, _a = divmod(sum(j % 3 for j in orders), 3)
                allowed = {(0, carry)}
                for j in orders:
                    allowed = {
                        (w + h, s + j // 3 + (h - 1) // 2)
                        for w, s in allowed
                        for h in range(1, 4 + 2 * j, 2)
                    }
                for w, s in allowed:
                    w -= e
                    if 0 <= w <= d:
                        counts += 1
                        assert w % 2 == 1 and s == k // 3 + (w - 1) // 2
                if k == 4:
                    print(
                        "order 4",
                        (r, positive),
                        "arity",
                        d,
                        "weight",
                        wgt,
                        "absolute",
                        (d + 5, wgt - 10),
                    )
                total += 1
    print("orders 1 through 18", total, "profiles", counts, "admissible form counts")
    assert factorial(12) == 12 * factorial(11)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    test_odd_contact()
    test_cubic()
    test_orders()
