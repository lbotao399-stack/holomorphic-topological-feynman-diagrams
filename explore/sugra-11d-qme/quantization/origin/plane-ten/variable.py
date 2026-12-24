"""Exact rank certificates in the variable first-block coefficient."""

from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

import sympy as sp

fixed = run_path(str(Path(__file__).with_name("fixed.py")))
Transfer, z, x = (fixed[k] for k in ("Transfer", "z", "x"))
A, G = z["A"], z["G"]


def exclude(seq, gmin, amax):
    assert seq and all(seq)
    if len(seq) == 1:
        assert seq[0].is_number
        return ()
    common = 0
    for p in seq[1:]:
        common = sp.gcd(common, sp.resultant(seq[0], p, A))
        if common and sp.degree(common, G) == 0:
            return ()
    assert common
    possible = set()
    for g in sp.ground_roots(common, G):
        if not g.is_integer or g < gmin:
            continue
        y = sp.gcd_list([p.subs(G, g) for p in seq])
        assert y
        for a in sp.ground_roots(y, A):
            if a.is_integer:
                assert a > amax, (a, g)
                possible.add(int(a))
    return tuple(sorted(possible))


def univariate():
    for m in (3, 4):
        seq = [
            z["entry"](m, k, t, A, G - 2 * A + 1)
            for k in x["gon"](m)
            for t in reversed(x["gon"](m - 1))
        ]
        possible = exclude(seq, 0, -2)
        print("Univariate degree", m, "possible slopes at nonnegative g", possible)


def choose(mat, size):
    """Use a specialization only to select nonzero minors."""
    w = mat.subs({A: -21, G: 17})
    rs = [list(w.T.rref()[1])]
    cs = [list(w.rref()[1])]
    assert len(rs[0]) == len(cs[0]) == size
    rng = Random(0)
    for seq, n in [(rs, mat.rows), (cs, mat.cols)]:
        for _ in range(500):
            if len(seq) >= 6:
                break
            row = sorted(rng.sample(range(n), size))
            if row in seq:
                continue
            r, c = (row, cs[0]) if seq is rs else (rs[0], row)
            if w.extract(r, c).det():
                seq.append(row)
    return rs, cs


def check(mat, size, gmin, amax):
    rs, cs = choose(mat, size)

    def det(i, j):
        v = mat.extract(rs[i], cs[j]).det(method="domain-ge")
        return sp.Poly(v, A, G, domain=sp.QQ).monic().as_expr()

    rr = [det(i, 0) for i in range(len(rs))]
    cc = [rr[0]] + [det(0, j) for j in range(1, len(cs))]
    a = sp.gcd_list(rr)
    b = sp.gcd_list(cc)
    assert sp.cancel(a * b / rr[0]).is_number and a and b
    return [
        exclude([sp.cancel(p / den) for p in seq], gmin, amax)
        for den, seq in [(a, rr), (b, cc)]
    ]


def cases():
    # Two pairs and alternating tails. The last number is the outgoing rank.
    yield (2, (A, 1), (6, 4), (2,), 18, False, -3, -4, 16)
    yield (1, (A, 1, 1), (8, 4, 4), (2, 2), 13, False, -6, -4, 49)
    yield (0, (A, 1, 1, 1), (10, 4, 4, 4), (2, 2, 2), 8, False, -9, -4, 0)
    # Ordered blocks with five transverse positions. B_x is absorbed into g.
    for f in (2, 3):
        yield (1, (A, 1), (6, 5), (f,), 10, False, -(6 - f), -1 - f, 11)
        yield (0, (A, 1, 1), (6, 5, 5), (f, f), 6, False, -2 * (6 - f), -1 - f, 0)
    for f, y in product((1, 2), (1, 2)):
        yield (1, (A, -1), (6, y + f), (f,), 12, False, 1 - y, -3, 13)
        yield (0, (A, -1, 1), (6, y + f + 1, 5), (f, 2), 7, True, -3 - y, -3, 0)


def variable():
    print(
        "q A B cross K gmin amax middle outgoing constant residual-rows residual-columns needed possible slopes"
    )
    for q, a, b, c, K, ordered, gmin, amax, out in cases():
        f = Transfer(a, b, c, ordered)
        if q:
            sample = Transfer((-21, *a[1:]), b, c, ordered)
            assert len(z["pivot"](sample, q, K, 70)[0]) == out
        n, r, v, mat = z["symbolic"](f, q + 1, K, G - 2 * A - b[0] + 1)
        dim = len(f.basis(q, K))
        need = dim - out - n
        possible = check(mat, need, gmin, amax)
        print(
            q,
            a,
            b,
            c,
            K,
            gmin,
            amax,
            dim,
            out,
            n,
            len(r),
            len(v),
            need,
            *possible,
            flush=True,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    univariate()
    variable()
