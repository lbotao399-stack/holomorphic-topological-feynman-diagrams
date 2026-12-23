"""Full vertical bracket through one active C mode, at h = 0, R = 2, s = 3.

The label (i, j, c) denotes D when c = 0 and C when c = 1.
A column has one exterior mode X, symmetric word Y and pole a**(-q).
The remaining power of mu is determined by the total C count.
"""

from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb

from flint import fmpz_mat

a = (0, 0, 0)
mu = (0, 0, 1)


def bracket(X, Z):
    i, j, c = X
    k, l, d = Z
    coeff = (j + 1 - c) * k - (l + 1 - d) * i
    if c + d > 1 or coeff == 0:
        return None, 0
    return (i + k - 1, j + l, c + d), coeff


def words(s, R=2):
    modes = [(i, j, c) for i in range(R + s + 2) for j in range(R + 1) for c in (0, 1)]
    even = [m for m in modes if m[:2] != (0, 0)]

    def parts(t, y, budget, start=0):
        if t == 0 and y == 0:
            yield ()
            return
        for v in range(start, len(even)):
            i, j, c = even[v]
            if i > t:
                break
            if j > y or c > budget:
                continue
            for rest in parts(t - i, y - j, budget - c, v):
                yield (even[v],) + rest

    for X in modes:
        for Y in parts(R + s + 1 - X[0], R - X[1], 1 - X[2]):
            q = len([v for v in Y if v[2] == 0]) - X[2] - s
            if q > 0:
                yield X, Y, q


def eval_axis(X, Y, q, s):
    # Translation residue with the common powers of lambda and mu removed.

    v = [0] * 4
    if X != a:
        return v
    profile = tuple(sorted((j, c) for i, j, c in Y if j or c))
    keys = [((2, 0),), ((2, 1),), ((1, 0), (1, 0)), ((1, 0), (1, 1))]
    if profile not in keys:
        return v
    z = 1
    for i, j, c in Y:
        z *= comb(j + 1 - c, i)
    l = keys.index(profile)
    if z:
        assert sum(1 for _, j, c in Y if j == 0 and c == 0) - q == s - [1, 0, 2, 1][l]
    v[l] = z
    return v


def column(w, n):
    X, Y, q = w
    exponent = Counter(Y)
    exponent[a] = -q
    exponent[mu] = n - X[2] - sum(v[2] for v in Y)

    # A one-cochain maps X to monomial Y. Use both argument orders antisymmetrically.
    @cache
    def split(target):
        i, j, c = target
        out = []
        for p in range(i + 2):
            for r in range(j + 1):
                for k in range(c + 1):
                    V = (p, r, k)
                    W = (i + 1 - p, j - r, c - k)
                    T, b = bracket(V, W)
                    if b:
                        assert T == target
                        out.append((V, W, b))
        return out

    v = Counter()

    def mon(exponents):
        return tuple(sorted((k, e) for k, e in exponents.items() if e))

    for A, B, b in split(X):
        if A < B:
            v[(A, B, mon(exponent))] += b
    for t, power in exponent.items():
        if not power:
            continue
        for Z, W, b in split(t):
            if Z == X:
                continue
            u = exponent.copy()
            u[t] -= 1
            u[W] += 1
            if u[a] >= 0:
                continue
            active = X[2] + Z[2] + sum(e for G, e in u.items() if G != mu and G[2] == 1)
            if active > 1:
                continue
            key = (Z, X, mon(u)) if Z < X else (X, Z, mon(u))
            v[key] += power * b * (1 if Z < X else -1)
    return {key: e for key, e in v.items() if e}


def run(s, n):
    A = list(words(s))
    row = {}
    columns = []
    for i, w in enumerate(A):
        col = column(w, n)
        columns.append(col)
        for key in col:
            row.setdefault(key, len(row))
    D = fmpz_mat(len(row), len(A))
    for i, z in enumerate(columns):
        for k, v in z.items():
            D[row[k], i] = v
    E = fmpz_mat([eval_axis(*w, s) for w in A])
    ker, null = D.nullspace()
    im = E.transpose() * ker
    reduced, b, rank = im.transpose().rref()
    print("s n dimensions nullity rank", s, n, D.nrows(), D.ncols(), null, rank)
    for i in range(rank):
        print(" ".join(str(Fraction(int(x), int(b))) for x in reduced.table()[i]))
    assert (D.nrows(), D.ncols(), null, rank) == (714, 314, 55, 2)
    assert D.rank() == D.ncols() - null and ker.rank() == null
    assert (D * ker).rank() == 0
    L = fmpz_mat([[-4, 0, 3, 0], [-5 * n, -51, 0, 18]])
    assert (L * im).rank() == 0
    # The last two rows are the independent Euler variations in indices 2 and 1.
    joint = fmpz_mat([[-4, 0, 3, 0], [-5 * n, -51, 0, 18], [1, 3, 0, 0], [1, 0, 1, 1]])
    print("Euler determinant", joint.det())
    assert int(joint.det()) == -45 * (n + 5)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    run(3, 1)
