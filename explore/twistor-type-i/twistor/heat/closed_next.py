"""Checks at topology degree one: corrected disk and closed Hessian, exterior and radial identities."""

from itertools import combinations, combinations_with_replacement
from collections import Counter
import json
from flint import fmpz_mpoly_ctx
import mixed_ward as w


def disk():
    curved = w.assemble(True)
    p = w.p
    w.p = w.zero
    try:
        affine = w.assemble(True)
        old = w.assemble(False)
    finally:
        w.p = p
    assert sum(affine) + sum(old) == 0
    assert sum(curved) - sum(affine) + 2 * (w.box(p) - w.box(w.zero)) == 0
    return dict(
        removed=[w.digest(x) for x in affine[1:]],
        change=w.digest(sum(curved) - sum(affine)),
    )


def hessian():
    # Test the first ordered slot after U, composing the last slot with the curl.
    x = fmpz_mpoly_ctx.get(tuple(f"a{i}" for i in range(18))).gens()
    U, Z, Y, k, h, t = [x[j : j + 3] for j in range(0, 18, 3)]
    b = tuple(ti - ki - hi for ti, ki, hi in zip(t, k, h))
    d = range(3)

    def dot(v, r):
        return sum(v[i] * r[i] for i in d)

    # Y denotes the entire weighted curl, h its differentiating momentum.
    # Derivative on e^T z_test is integrated off this product.
    M = lambda v, p: [[a * x for x in p] for a in v]
    A, B, C = M(U, k), M(Z, b), M(Y, h)
    tr = sum(
        A[i][j] * (C[j][r] * B[r][i] - B[j][r] * C[r][i])
        for i in d
        for j in d
        for r in d
    )
    E = dot(U, h) * dot(Y, b) * dot(Z, k) - dot(Y, k) * dot(U, b) * dot(Z, h)
    assert tr == -E
    return len(E.to_dict())


def perm(L):
    return (-1) ** sum(a > b for a, b in combinations(L, 2))


def differential(terms, contract):
    out = Counter()
    for (p, f), weight in terms.items():
        if contract:
            for a, i in enumerate(f):
                out[tuple(sorted(p + (i,))), f[:a] + f[a + 1 :]] += weight * (-1) ** a
        else:
            for a, i in enumerate(p):
                if i not in f:
                    out[p[:a] + p[a + 1 :], tuple(sorted((i,) + f))] += weight * perm(
                        (i,) + f
                    )
    return out


def homotopy():
    refs = []
    for m in range(1, 4):
        k = 4 - m
        tests = 0
        for j in range(2 * m + 3):
            for p in combinations_with_replacement(range(3), j):
                for f in combinations(range(3), k):
                    t = {(p, f): 1}
                    a = differential(differential(t, True), False)
                    b = differential(differential(t, False), True)
                    assert dict(
                        (c, a[c] + b[c]) for c in (a.keys() | b.keys()) if a[c] + b[c]
                    ) == {(p, f): j + k}
                    tests += 1
        refs.append(dict(vectors=m, fixed=k, tests=tests))
    return refs


if __name__ == "__main__":
    print(
        json.dumps(dict(disk=disk(), hessian=hessian(), homotopy=homotopy()), indent=2)
    )
