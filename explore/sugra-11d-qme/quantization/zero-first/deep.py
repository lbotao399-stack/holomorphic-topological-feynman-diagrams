"""Checks on the common-factor support bound and the last polarized bracket."""

from itertools import combinations_with_replacement, permutations
from math import comb
from random import Random


def parity(order):
    return (-1) ** sum(i > j for k, i in enumerate(order) for j in order[k + 1 :])


def wedge(*forms):
    out = {(): 1}
    for form in forms:
        new = {}
        for key, coeff in out.items():
            for axes, value in form.items():
                order = key + axes
                if len(set(order)) == len(order):
                    canonical = tuple(sorted(order))
                    new[canonical] = new.get(canonical, 0) + coeff * value * parity(
                        order
                    )
        out = {key: value for key, value in new.items() if value}
    return out


def column(values):
    return {(i,): v for i, v in enumerate(values) if v}


def sharp(four):
    return [
        (-1) ** i * four.get(tuple(j for j in range(5) if j != i), 0) for i in range(5)
    ]


def det(*cols):
    out = 0
    for order in permutations(range(1, 5)):
        term = parity(order)
        for col, i in zip(cols, order):
            term *= col[i]
        out += term
    return out


def last():
    rng = Random(41069)
    nonzero = 0
    for _ in range(500):
        p, r, total, s = [[rng.randrange(-5, 6) for _ in range(5)] for _ in range(4)]
        q = [a - b for a, b in zip(total, p)]
        a = wedge(column(p), column(r))
        b = wedge(column(q), column(s))
        c = wedge(column(r), column(s))
        assert not wedge(a, c) and not wedge(b, c)
        assert not wedge(column(p), a)
        assert not wedge(column(q), b)
        assert not wedge(column(r), c)
        y = sharp(wedge(a, b))
        assert not sum(x * u for x, u in zip(total, y))
        assert y[0] == det(p, r, total, s)
        nonzero += bool(y[0])
    assert nonzero > 400
    print(f"500 polarized tests: {nonzero} with nonzero vertical component")


def counts():
    dims = []
    for r in range(8):
        size = sum(
            any(mon)
            for d in range(1, r + 2)
            for mon in combinations_with_replacement(range(5), d)
        )
        assert size == comb(r + 6, 5) - (r + 2)
        dims.append(size)
    print("commuting dimensions:", *dims)
    for k in range(7, 150):
        t = 2 * k - 3
        m = t + 7
        first = next(r for r, size in enumerate(dims) if size >= 3 * t + 19)
        for w in range(1, m + 1, 2):
            cap = 3 * (m - w) + 2 * w
            if cap >= dims[first]:
                assert w == 1 and cap - dims[first] <= 1
        if k in (7, 8, 18, 19):
            print(f"k={k}, m={m}: first r={first}, 3m-M={3 * m - dims[first]}")


if __name__ == "__main__":
    counts()
    last()
