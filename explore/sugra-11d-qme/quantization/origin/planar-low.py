"""Independent tests for the six-letter planar argument. Standard library only."""

from itertools import combinations, permutations
from random import Random

P = 1009


def area(a, b):
    return a[0] * b[1] - a[1] * b[0]


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def balanced(triple):
    return tuple(triple) + (tuple(-sum(t) for t in zip(*triple)),)


def args(ps):
    return area(ps[0], ps[1]), area(ps[0], ps[2]), area(ps[1], ps[2])


def fusion(ps, f):
    ans = 0
    for i, j in combinations(range(len(ps)), 2):
        reduced = (add(ps[i], ps[j]),) + tuple(
            p for k, p in enumerate(ps) if k not in (i, j)
        )
        ans += (-1) ** (i + j) * area(ps[i], ps[j]) * f(reduced)
    return ans


def three(ps, r):
    h = r - 1
    a, b, c = args(ps)
    return a ** (h - 4) * c**2 * (-b) ** 2


def differential(ps, r):
    return fusion(ps, lambda x: three(x, r))


def rank_test(r):
    """The four-slot polynomial has r determinants and at least three copies of p1."""
    powers = [
        (i, j, r - i - j) for i in range(r + 1) for j in range(r + 1 - i) if i + j >= 3
    ]
    rnd = Random(9012 + r)

    def terms(ps):
        a, b, c = args(ps)
        return [pow(a, i, P) * pow(b, j, P) * pow(c, k, P) % P for i, j, k in powers]

    def points(n):
        return balanced([(rnd.randrange(P), rnd.randrange(P)) for _ in range(n - 1)])

    basis = {}

    def accept(row):
        col = {i: v % P for i, v in enumerate(row) if v % P}
        while col:
            key = min(col)
            if key not in basis:
                inv = pow(col[key], -1, P)
                basis[key] = {i: v * inv % P for i, v in col.items()}
                return
            q = col[key]
            for i, v in basis[key].items():
                a = (col.get(i, 0) - q * v) % P
                if a:
                    col[i] = a
                else:
                    col.pop(i, None)

    for _ in range(len(powers) + 5):
        ps = list(points(4))
        v = terms(ps)
        for i in range(3):
            swapped = ps.copy()
            swapped[i], swapped[i + 1] = swapped[i + 1], swapped[i]
            accept([k + j for k, j in zip(v, terms(swapped))])
    before = len(basis)
    for _ in range(len(powers) - before + 10):
        ps = points(5)
        row = [0] * len(powers)
        for i, j in combinations(range(5), 2):
            reduced = (add(ps[i], ps[j]),) + tuple(
                p for k, p in enumerate(ps) if k not in (i, j)
            )
            coeff = (-1) ** (i + j) * area(ps[i], ps[j])
            for m, v in enumerate(terms(reduced)):
                row[m] += coeff * v
        accept(row)
    assert len(powers) - len(basis) == int(r % 2 == 0)
    print(
        "degree",
        r,
        "terms",
        len(powers),
        "alternating",
        len(powers) - before,
        "closed upper bound",
        len(powers) - len(basis),
    )


def check_pairs(r):
    def f(ps):
        total = 0
        for perm in permutations(range(4)):
            sign = (-1) ** sum(i > j for i, j in combinations(perm, 2))
            a, b, c = args([ps[i] for i in perm])
            total += sign * a ** (r - 3) * b * b * c
        return total

    e = (1, 0)
    q, k = (2, 3), (3, -2)
    u, v = area(e, q), area(e, k)
    for a, b in [(-2, 3), (2, 5), (5, 3)]:
        ps = balanced([(a, 0), (b, 0), q, k])

        def difference(a, b, k=k):
            def G(q, k):
                return f(balanced([(b, 0), q, k]))

            return a * (
                u * G(add((a, 0), q), k) + v * G(q, add((a, 0), k)) - (u + v) * G(q, k)
            )

        tail = 0
        for i, j in combinations(range(2, 5), 2):
            reduced = (add(ps[i], ps[j]),) + tuple(
                p for k, p in enumerate(ps) if k not in (i, j)
            )
            tail += (-1) ** (i + j) * area(ps[i], ps[j]) * f(reduced)
        assert fusion(ps, f) == tail - difference(a, b) + difference(b, a)


def main():
    if not __debug__:
        raise RuntimeError("Run with assertions")
    pts = balanced([(1, 0), (0, 1), (1, 2)])
    for r in range(10, 100):
        if r % 2 == 0:
            h = r - 1
            assert differential(pts, r) == 4 * 2**h - 3**h - 5
    print("even degree boundary at 10", differential(pts, 10))
    for r in range(10, 19):
        check_pairs(r)
        rank_test(r)


if __name__ == "__main__":
    main()
