"""Two profiles for the weight-eight planar relative class."""

from collections import Counter
from math import comb, factorial, perm

from check_ham import boundary
from check_relative import add, kill_raising, profiles, words


def T(u, v, order):
    (a, b), x = u
    (c, d), y = v
    if not x * y:
        return (0, 0), 0
    scalar = sum(
        (-1) ** j
        * comb(order, j)
        * perm(a, order - j)
        * perm(b, j)
        * perm(c, j)
        * perm(d, order - j)
        for j in range(order + 1)
    )
    return (a + c - order, b + d - order), scalar * x * y


def gkf(w):
    pf = tuple(a + b for a, b in w)
    if pf not in ((1, 1, 3, 3, 4, 4, 6), (1, 1, 4, 4, 4, 4, 4)):
        return 0
    assert w[0:2] == ((0, 1), (1, 0))
    l1, l2, *args = [(u, 1) for u in w]
    area = T(l1, l2, 1)[1]
    if pf[2] == 4:
        det = 1
        for i, ((a, b), _) in enumerate(args):
            assert a == i and b == 4 - i
            det *= factorial(a) * factorial(b)
        return 20160 * area * det
    c1, c2, d1, d2, s = args
    d = T(d1, d2, 1)
    return area * (
        9 * T(c1, c2, 3)[1] * T(d, s, 6)[1] - T(T(T(c1, c2, 1), d, 2), s, 6)[1]
    )


def check_closure():
    count = nonzero = raised = tests = 0
    for pf in profiles(8):
        if len(pf) == 7:
            group = words(pf)
            for w in group[0]:
                count += 1
                nonzero += int(gkf(w) != 0)
            for w in group[-2]:
                raised += 1
                total = 0
                for i, (a, b) in enumerate(w):
                    t = (a + 1, b - 1)
                    if b and t not in w:
                        total += b * gkf(w[:i] + (t,) + w[i + 1 :])
                assert total == 0
        if len(pf) == 8:
            for w in words(pf)[0]:
                tests += 1
                assert sum(z * gkf(k) for k, z in boundary(w).items()) == 0
    print("nonzero", nonzero, "of", count, "raising", raised, "boundaries", tests)
    sample = ((0, 1), (1, 0), (0, 3), (1, 2), (0, 4), (3, 1), (6, 0))
    print("sample", sample, gkf(sample))
    assert gkf(sample) == 447897600


def check_rank(prime):
    proj = {}
    for pf in profiles(8):
        if len(pf) == 6:
            proj.update(kill_raising(pf, prime)[1])
    ordinary = {}
    augmented = {}
    for pf in profiles(8):
        if len(pf) != 7:
            continue
        for w in kill_raising(pf, prime)[0]:
            column = Counter()
            for y, c in boundary(w).items():
                for u, z in proj.get(y, {}).items():
                    column[u] += z * c
            column = {k: t % prime for k, t in column.items() if t % prime}
            add(column.copy(), ordinary, prime)
            if gkf(w) % prime:
                column[()] = gkf(w) % prime
            add(column, augmented, prime)
    print("prime", prime, "rank", len(ordinary), "augmented", len(augmented))
    assert (len(ordinary), len(augmented)) == (9, 10)


if __name__ == "__main__":
    check_closure()
    for prime in (251, 1009):
        check_rank(prime)
