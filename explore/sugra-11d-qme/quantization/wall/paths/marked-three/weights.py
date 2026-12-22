"""Normal weights and the ambient resonant shear for marked-three."""

from collections import Counter
from itertools import combinations, product
from math import factorial

normals = (-1, 1, 3)
w = tuple(sum(normals) - a - 5 for a in normals)
assert w == (-1, -3, -5)


def monomials(N):
    return [
        (i, j)
        for i in range(N // 4 + 1)
        for j in range(N // 6 + 1)
        if 4 * i + 6 * j == N
    ]


def poles():
    for s, p in ((6, 2), (5, 5)):
        for a in range(max(p - 2, 0), min(3, p) + 1):
            marks = (
                {8}
                if p == 5
                else ({5} if not a else {sum(x) for x in combinations(normals, a)})
            )
            survivors = set()
            possible = set()
            max_Rn = (30 - 2 * s - p + a) // 2
            for n in range(max_Rn + 1):
                k = 3 * n - a
                if k < 0:
                    continue
                for R in range(max_Rn + 1 - n):
                    M = 10 + 2 * n - a - R
                    A = 16 - 2 * s + 2 * M - 2 * (k + 3) - p + a
                    assert A == 30 - 2 * s - p + a - 2 * n - 2 * R >= 0
                    assert 3 * (M + R) - 2 * (k + 3) + a == 24
                    A2 = (A + 1) // 2
                    # Each zero mode must use at least one horizontal derivative.
                    for m in range((1 if R else 0), R + A + 1):
                        for l, U in product(range(m + 1), sorted(marks)):
                            N = (
                                -sum(w)
                                - k * w[0]
                                + U
                                + 3 * R
                                - 4 * l
                                - A2
                                - (64 - 5 * s)
                            )
                            choices = monomials(N)
                            if not choices:
                                continue
                            assert choices in ([(0, 0)], [(1, 0)])
                            possible.add(N)
                            if R > l:
                                continue
                            survivors.add((n, R))
                            d = R + m + 1
                            assert d <= 3 and n - 1 >= 2 * d
                            for I in combinations(range(3), a):
                                js = tuple(n - int(i in I) for i in range(3))
                                assert sum(js) == k
                                assert factorial(js[1]) // factorial(js[1] - 2 * d) > 0
            print(
                "s p a",
                s,
                p,
                a,
                "coefficient degrees",
                sorted(possible),
                "remaining (n,R)",
                sorted(survivors),
            )
            if p == 5:
                assert not possible
            else:
                assert (
                    survivors
                    == ({(7, 0), (7, 1), (8, 0)}, {(8, 0)}, {(8, 0), (8, 1), (9, 0)})[a]
                )


def apply(row):
    """The shear generator in the polynomial model of normal Laurent classes."""
    out = Counter()
    for (slot, j), c in row.items():
        r = j[1]
        if r >= 2:
            out[slot, (j[0] + 1, r - 2, j[2])] += r * (r - 1) * c
        if r and 1 in slot and 0 not in slot:
            new = tuple(sorted((set(slot) - {1}) | {0}))
            out[new, (j[0], r - 1, j[2])] += 2 * r * c
    return {k: v for k, v in out.items() if v}


def check_operator():
    tested = 0
    for n in (7, 8, 9):
        for a in range(3):
            for I in combinations(range(3), a):
                j = tuple(n - int(i in I) for i in range(3))
                row = {(I, j): 1}
                for d in range(1, 4):
                    row = apply(row)
                    goal = (I, (j[0] + d, j[1] - 2 * d, j[2]))
                    assert row[goal] == factorial(j[1]) // factorial(j[1] - 2 * d)
                    assert all(sum(u) == sum(j) - d for t, u in row)
                    assert all(t <= I for t, u in row)
                    tested += 1
    print("triangular operator checks", tested)


def resonance():
    lam = (2, 1, -3)
    assert sum(lam) == 0
    b = sum(i * i for i in lam) // 2
    c = -(lam[0] * lam[1] * lam[2])
    assert (b, c) == (7, 6) and 3 * (lam[1] ** 2 - lam[0] ** 2) == -9
    # Eigenvectors multiplied by lambda to clear denominators.
    for v in lam:
        assert v and v**3 == b * v - c
    for r in range(2, 10):
        # Basis of (beta+1).v=0 for beta=(r+1,r-2,r).
        images = []
        for x, y, z in ((1 - r, r + 2, 0), (-r - 1, 0, r + 2)):
            assert (r + 2) * x + (r - 1) * y + (r + 1) * z == 0
            t = ((r + 2) * x - 2 * y, (r + 1) * y, (r + 1) * z)
            assert sum(t) == 0
            images.append(t)
        x, y = images
        assert x[1] * y[2] - x[2] * y[1]
    print("resonance eigenvalues", *lam, "companion coefficients", b, c)


if __name__ == "__main__":
    poles()
    check_operator()
    resonance()
