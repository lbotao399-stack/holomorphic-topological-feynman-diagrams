"""Finite translation row in degree eleven, at the test prime."""

from math import comb
from pathlib import Path
from runpy import run_path

folder = Path(__file__).resolve().parent.parent
one = run_path(str(folder / "plane-witt-mark.py"))
two = run_path(str(folder / "plane-witt-pair.py"))
one["mark"].__globals__["slots"] = 3
one["action"].cache_clear()
two["init"](3, 1, 2)
insert = one["insert"]
sub = one["sub"]
rank = one["rank"]
p = one["p"]


def alt(order, degree, c):
    # Old slots (0,1,2) become (2,0,1).
    def rotate(poly):
        y = {}
        for (a, b, f), k in poly.items():
            for j in range(degree + 1 - f):
                for i in range(1 + b):
                    insert(
                        y,
                        (i, a + b - i, j),
                        k
                        * (-1) ** (degree - j + a + b - i)
                        * comb(degree - f, j)
                        * comb(b, i),
                    )
        return y

    w = {(0, order, c): 1}
    x = {}
    for _ in range(3):
        for (a, b, i), f in w.items():
            for j, d, g in [(a, i, f), (b, degree - i, -f)]:
                if j:
                    if d < degree:
                        insert(x, d + 1, -g * (degree - d) * pow(d + 1, -1, p))
                elif d or not order:
                    insert(x, d, g)
        w = rotate(w)
    return x


def multiplicity(order, degree):
    return rank(alt(order, degree, c) for c in range(degree + 1))


def row(alg, q, D, t, m):
    def basis(r):
        return [
            (w, x)
            for k in range(D + 1)
            for w in one["base"]["words"](r, k)
            for x in two["poly"](t, m + (alg is two), D - k)
        ]

    def boundary_rank(deg):
        if not deg:
            return 0

        def bd(e):
            w, x = e
            y = alg["A"]({e: 1}, m)
            for b, k in one["bracket"](w).items():
                insert(y, (b, x), k)
            return y

        return rank(bd(u) for u in basis(deg))

    N = len(basis(q))
    ri = boundary_rank(q + 1)
    ro = boundary_rank(q)
    return N, ri, ro, N - ri - ro


def check():
    print("mark t active order D multiplicity dimension in out residual")
    sums = [0, 0]
    for m in range(2):
        for t in range(4 + m, 7 - m):
            q = 6 - t - m
            v = 28 + t - m
            for order in range(2):
                mu = multiplicity(order, v)
                D = 34 + m - 3 * t - order
                res = row(one, q, D, t, m)
                print(m, t, 0, order, D, mu, *res)
                sums[m] += mu * res[-1]
            if q > 0 and (v + 1) % 2:
                assert t == 4 and not m
                res = row(two, q - 1, 20, t, 0)
                sums[m] += res[-1]
                print(m, t, 1, 0, 20, 1, *res)
    print("Upper bounds", *sums)
    assert sums == [42, 0]


if __name__ == "__main__":
    check()
