"""Derivative-free SU(2) gauge invariants in all flavour sectors through deficit nine."""

from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, combinations_with_replacement

import sympy as sp

from operators import N, cartan, fermions, restrict

scalars = [N.lid(j, 0, 0, a) for j in (1, 2, 4) for a in range(3)]


def weight(m):
    p, q, r = (sum((N.LJ[x] >> i) & 1 for x in m) for i in range(3))
    return p - q, q - r, sum(N.W[N.LC[x]] for x in m)


def zero_weights(a, b, wt):
    groups = defaultdict(list)
    for v in combinations(fermions, b):
        groups[weight(v)].append(v)
    for u in combinations_with_replacement(scalars, a):
        for v in groups.get(tuple(y - x for x, y in zip(weight(u), wt)), ()):
            yield tuple(sorted(u + v))


def weyl(m, k):
    v = tuple(x + 2 - 2 * N.LC[x] for x in m)
    s, r = N.ksort(v)
    return s * (-1) ** (k + sum(N.LC[x] == 1 for x in m)), r


def linear_kernel(images, vectors):
    return [
        N.plin([(x, vectors[j]) for j, x in d.items()]) for d in N.kernel_cols(images)
    ]


@cache
def block(a, b, parity, wt):
    """Zero weights, Weyl parity, then the two flavour raising operators."""
    images, vectors = [], []
    for m in zero_weights(a, b, wt):
        s, r = weyl(m, parity)
        if m > r or (m == r and s < 0):
            continue
        p = {m: 1, r: s}
        images.append(
            {
                (i,) + u: c
                for i, op in enumerate((N.D_12, N.D_23))
                for u, c in N.apply(op, p).items()
            }
        )
        vectors.append(p)
    return linear_kernel(images, vectors)


def allowed(a, b, k, wt):
    if k < 0:
        return []
    vectors = block(a, b, k % 2, wt)

    def test(p):
        for _ in range(k + 1):
            p = N.apply(N.D_E, p)
        return p

    return linear_kernel([test(p) for p in vectors], vectors)


@cache
def basis(n, t, d, wt, stable=False):
    # t = -1 for a primitive, 0 for a class. 3Y - total theta charge = d+3t.
    vectors = []
    for a in range((d + 3 * t) // 2 + 1):
        b = d + 3 * t - 2 * a
        k = 7 + 2 * n + t - a - b
        if 0 <= b <= 9:
            vectors.extend(block(a, b, k % 2, wt) if stable else allowed(a, b, k, wt))
    return vectors


def q0(n, t, p):
    """Classical differential at x_123 = h. Separate radial and two orbit derivatives."""
    k = 7 + 2 * n + t - len(next(iter(p)))
    assert k >= 0 and all(len(m) == 7 + 2 * n + t - k for m in p)
    result = N.Q0(p)
    for i, q in [(-1, N.apply(N.D_E, p)), (0, p), (1, N.apply(N.D_F, p))]:
        coefficient = F(-i, 2) if i else k
        for m, v in N.pmul(N.q0_letter(cartan + i, True), q).items():
            N.padd(result, m, v * coefficient)
    return result


def columns(n, t, d, wt):
    return [q0(n, t, p) for p in basis(n, t, d, wt)]


def rank(columns):
    return len(columns) - len(N.kernel_cols(columns))


def split_q0(n, t, p):
    """The restriction of a sum may contain components of several radial degrees."""
    parts = defaultdict(dict)
    for m, v in p.items():
        parts[len(m)][m] = v
    return N.plin([(1, q0(n, t, r)) for r in parts.values()])


def possible(d):
    for a in range(d + 1):
        for b in range(a + 1):
            c = d - a - b
            if 0 <= c <= b:
                yield (b - a, c - b, 0)


def expected(n, d, wt):
    """Multiplicities from the core and one-graviton products."""
    if d < 6:
        return 0
    core = [(0, 0, 0), (-1, 0, 0), (0, -1, 0), (0, 0, 0)]
    hair = {8: [(0, -1, 0)], 9: [(0, 0, 0), (-1, -1, 0)]}
    return int(wt == core[d - 6]) + int(n >= 1 and wt in hair.get(d, []))


def minor(t, d, wt):
    """Take independent columns and coefficient rows at n=2. Evaluate their pencil."""
    assert basis(2, t, d, wt) == basis(2, t, d, wt, True) == basis(3, t, d, wt)
    a, b = columns(2, t, d, wt), columns(3, t, d, wt)
    independent = []
    for j, p in enumerate(a):
        if rank([a[i] for i in independent] + [p]) > len(independent):
            independent.append(j)
    rows = [m for m, _ in N.rref([a[i] for i in independent])]
    n = sp.Symbol("n")
    mat = sp.Matrix(
        [
            [
                a[j].get(m, 0) + (n - 2) * (b[j].get(m, 0) - a[j].get(m, 0))
                for j in independent
            ]
            for m in rows
        ]
    )
    det = sp.factor(mat.det(method="domain-ge"))
    assert len(rows) == rank(a) and det != 0
    assert all(
        not (r.is_integer and r >= 2)
        for r in sp.polys.polytools.ground_roots(sp.Poly(det, n))
    ), (t, d, wt, det)
    return det


def check(n, d, wt):
    incoming, outgoing = (columns(n, t, d, wt) for t in (-1, 0))
    result = len(incoming), len(outgoing), rank(incoming), rank(outgoing)
    assert all(not split_q0(n, 0, p) for p in incoming)
    assert rank(basis(n, 0, d, wt) + incoming) == len(outgoing)
    assert result[1] - sum(result[2:]) == expected(n, d, wt), (n, d, wt, result)
    return result


def full_components(n, t):
    """No slice. Compare on the entire independently constructed singlet basis."""
    g = N.GBasis((4 + 2 * n,) * 3, 0, 0, 7 + 2 * n + t)
    restricted = [restrict(p) for p in g.vecs]
    bs = basis(n, t, 9, (0, 0, 0))
    assert g.dim == len(bs) == rank(restricted) == rank(restricted + bs)
    for p, q in zip(g.vecs, restricted):
        assert restrict(N.Q0(p)) == split_q0(n, t, q)
    N.clear_caches()
    print("unsliced singlet basis and differential", n, t, g.dim)


if __name__ == "__main__":
    print(
        "deficit, flavour gaps | (domain, middle, incoming, outgoing) at n = 0, 1, 2 | determinants from n=2"
    )
    count = 0
    for d in range(10):
        for wt in possible(d):
            counts = [check(n, d, wt) for n in range(3)]
            dets = [minor(t, d, wt) for t in (-1, 0)]
            print(d, -wt[0], -wt[1], *counts, *dets, flush=True)
            count += 1
    print("weights", count)
    for n in (0, 1, 2):
        for t in (-1, 0):
            full_components(n, t)
