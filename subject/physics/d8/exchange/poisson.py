"""Diagonal primary probes on arbitrary quintics. Compare to ordered mixed graphs."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations, product
from math import factorial, prod

from mixed import one, sign


def derivative(indices):
    """Fifth derivative of the monomial symmetric polynomial of matching shape."""
    shape = tuple(sorted(Counter(indices).values(), reverse=True))
    return shape, prod(factorial(i) for i in shape)


def rank(rows):
    basis = {}
    for row in rows:
        v = defaultdict(Q, row)
        for pivot, b in sorted(basis.items()):
            if v[pivot]:
                f = v[pivot]
                for index, value in b.items():
                    v[index] -= f * value
        if any(v.values()):
            key = min(i for i in v if v[i])
            basis[key] = {i: Q(x, v[key]) for i, x in v.items() if x}
    return sorted(basis)


def classification():
    for n in range(1, 6):
        shapes = {derivative(t)[0] for t in combinations_with_replacement(range(n), 5)}
        rows = []
        for i, j, k in product(range(n), repeat=3):
            if i in (j, k):
                continue
            for u, v in combinations_with_replacement(range(n), 2):
                row = Counter()
                a, b = derivative([i, j, k, u, v])
                row[a] += b
                if j == k:
                    a, b = derivative([j, i, i, u, v])
                    row[a] += b
                rows.append(row)
        pivots = rank(rows)
        assert set(pivots) == shapes - {(5,)}
        print(
            "rank",
            n,
            "shapes",
            len(shapes),
            "tested",
            len(rows),
            "independent",
            len(pivots),
            "kernel",
            shapes - set(pivots),
        )


def determinant(rows):
    return sum(
        sign(p) * prod(r[j] for r, j in zip(rows, p, strict=True))
        for p in permutations(range(len(rows)))
    )


def waves(polynomial, fields):
    """Trace projection followed by full polarization on a list of diagonal waves."""
    total = Q()
    for words, value in polynomial.items():
        for indices in product(range(len(fields)), repeat=len(words)):
            orders = tuple(tuple(int(a) - 1 for a in w) for w in words)
            counts = Counter()
            for j, w in zip(indices, orders, strict=True):
                counts[j] += len(w)
            if any(counts[j] != len(p) for j, p in enumerate(fields)):
                continue
            order = [j for j, w in zip(indices, orders, strict=True) for _ in w]
            factor = sign(order)
            for j, momenta in enumerate(fields):
                slots = [
                    a for a, b in zip(indices, orders, strict=True) if a == j for a in b
                ]
                factor *= determinant([[p[a] for a in slots] for p in momenta])
            total += factor * value
    return total


def example():
    first, _second, _third, fourth = axes = tuple(
        tuple(int(i == j) for j in range(4)) for i in range(4)
    )
    for I, fields in [
        ("12", [axes[:3], [first, fourth, (-2, -1, -1, -1)]]),
        ("12", [axes, [(-1, 0, 0, 0), (0, -1, -1, -1)]]),
        ("", [axes]),
    ]:
        p = tuple(
            -sum(x) for x in zip(*[v for slot in fields for v in slot], strict=True)
        )
        if I:
            assert p == (0,) * 4
        else:
            assert p == (-1,) * 4
        pairs = []
        for name in ("left", "rank", "sigma1", "sigma2"):
            diff, opened, closed = one(I, name)
            x = waves(opened, fields)
            assert x == waves(closed, fields)
            assert not waves(diff, fields)
            pairs.append(int(x))
            assert x == pairs[-1]
        if I:
            expected = [0, 0, 0, 2] if len(fields[0]) == 3 else [0, 0, -1, 1]
        else:
            expected = [1, 1, -5, 10]
        assert pairs == expected, pairs
        print(
            "PV",
            I or "scalar",
            "external momentum",
            p,
            "colour lengths",
            list(map(len, fields)),
            "open = closed",
            pairs,
        )


def moyal():
    # Normalized coefficient of d_2 in the momentum exponential. For each
    # ordered triple the two bracketings agree, including the cyclic trace.
    cases = 0
    for x, y, z in product(product((-1, 0, 1), repeat=2), repeat=3):
        p = x[0] * y[1] - x[1] * y[0]
        q = y[0] * z[1] - y[1] * z[0]
        r = x[0] * z[1] - x[1] * z[0]
        for n in range(6):

            def coeff(a, b, n=n):
                return sum(
                    Q(a**l * b ** (n - l), 2**n * factorial(l) * factorial(n - l))
                    for l in range(n + 1)
                )

            assert coeff(p, q + r) == coeff(p + r, q)
            if all(i + j + k == 0 for i, j, k in zip(x, y, z, strict=True)):
                assert p == q == -r
            cases += 1
    print("ordered Moyal associativity tests", cases)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    classification()
    example()
    moyal()
