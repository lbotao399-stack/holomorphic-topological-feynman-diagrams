"""Two tetrahedra at eighteen letters and alternating root-triple tests at nineteen."""

import os
import sys
from fractions import Fraction
from itertools import combinations, permutations
from math import comb
from pathlib import Path

import numpy as np

wall = Path(os.environ.get("WALL_ROOT", Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(wall / "support"))
import verify19 as previous  # noqa: E402

sys.path.insert(0, str(wall / "h1"))
from cartan import P, R, pair, power  # noqa: E402

ii = next(k for k in range(P) if (k * k + 1) % P == 0)
M = np.array(
    [
        [1, ii, 0, 0, 0, 0, 0, 0],
        [0, 0, 1, ii, 0, 0, 0, 0],
        [0, 0, 0, 0, 1, ii, 0, 0],
        [0, 0, 0, 0, 0, 0, 1, -1],
    ],
    dtype=np.int64,
)


def reflection(s):
    v = np.array(
        [pow(3 + 7 * j + 11 * s, 9, P) for j in range(7)] + [pow(45 + 11 * s, 9, P)],
        dtype=np.int64,
    )
    a = (M - 2 * (M @ v[:, None]) @ v[None, :] * pow(int(v @ v), -1, P)) % P
    assert not (a @ a.T % P - np.diag([0, 0, 0, 2])).any()
    assert (a[-1] == M[-1] % P).all()
    return (a @ R.T) % P


def det(a, b, c):
    return np.sum(a * np.cross(b, c), axis=1) % P


def mul(*args):
    u = 1
    for a in args:
        u = u * a % P
    return u


def triples():
    out = []
    for i in range(240):
        J = np.where(pair[i] == 1)[0]
        s, t = np.where(pair[J[:, None], J[None, :]] == 1)
        out.append(np.array([np.full_like(s, i), J[s], J[t]]))
    return np.concatenate(out, axis=1).T


T = triples()
left_ids, J = np.where(pair != 0)


def triple_test(A):
    X, Y, Z, H = [v[T] for v in A]
    D = det(X, Y, Z)
    U = det(X, H, Z)
    V = det(X, Y, H)
    C = (X[:, 0] * Y[:, 1] - X[:, 1] * Y[:, 0]) % P
    W = (X[:, 0] * H[:, 1] - X[:, 1] * H[:, 0]) % P
    B = (X[:, 0] * Z[:, 1] - X[:, 1] * Z[:, 0]) % P
    # 963 -> 952
    first = mul(6, D, U, V, C, C, C) + mul(9, D, D, V, C, C, W)
    adj = mul(3, D, -2 * U, V, C, C, C) + mul(9, D, V, V, C, C, B)
    # (11,5,2) and (9,6,3), followed by their two H slots.
    F = mul(C, C, C, X[:, 1], power(X[:, 2], 5))
    G = power(X[:, 2], 3)

    def total(*factors):
        return int(mul(*factors).sum()) % P

    return (
        total(F, D, D),
        total(G, C, C, C, D, D, D),
        total(F, V, V),
        total(G, 5 * first + 2 * adj),
    )


def pair_test(A):
    X, Y, _Z, H = A
    a, b, c, d, h, k = X[left_ids], X[J], Y[left_ids], Y[J], H[left_ids], H[J]
    D = (a * d - c * b) % P
    U = (h * d - c * k) % P
    V = (a * k - h * b) % P
    wt = pair[left_ids, J]

    def g(j, p, w):
        # t^p s^(2-p) z^w in (D+tU+sV-zsU)^j (a+zc+th)^m(b+zd+tk)^n
        m, n = 7 - j, 11 - j
        ans = 0
        for x in range(min(j, p) + 1):
            y = 2 - p
            for z in range(min(y, w) + 1):
                if x + y > j:
                    continue
                left = mul(
                    comb(j, x) * comb(j - x, y) * comb(y, z) * (-1) ** z,
                    power(D, j - x - y),
                    power(U, x + z),
                    power(V, y - z),
                )
                for r in range(p - x + 1):
                    for ell in range(w - z + 1):
                        v = p - x - r
                        e = w - z - ell
                        if r + ell > m or v + e > n:
                            continue
                        one = mul(
                            comb(m, r) * comb(m - r, ell),
                            power(a, m - r - ell),
                            power(c, ell),
                            power(h, r),
                        )
                        two = mul(
                            comb(n, v) * comb(n - v, e),
                            power(b, n - v - e),
                            power(d, e),
                            power(k, v),
                        )
                        ans += int((mul(wt, left, one, two)).sum())
        return ans % P

    out = {}
    for j in [3, 5, 6]:
        for p in [0, 1, 2]:
            width = 18 - 2 * j + 2 - 2 * p

            weight = 1
            v = g(j, p, 0)
            for k2 in range(1, p + 1):
                weight = weight * (2 - p + k2) * pow(width + 1 + k2, -1, P) % P
                v += weight * g(j, p - k2, k2)
            out[j, p] = v % P
    return out


def octic_square(A, k):
    x, y = A[:2]
    D = (np.outer(x, y) - np.outer(y, x)) % P
    return (
        int((power(D, k) * (np.outer(power(x, 8 - k), power(x, 8 - k)) % P)).sum()) % P
    )


def minor(rows, columns):
    n = len(columns)
    total = 0
    for order in permutations(range(n)):
        v = (-1) ** sum(x > y for x, y in combinations(order, 2))
        for j, x in enumerate(order):
            v = v * rows[j][columns[x]] % P
        total += v
    return total % P


def roots_test():
    assert len(T) == 362880
    shapes = [(14, 4, 1), (13, 5, 1), (11, 7, 1), (12, 6, 1)]
    samples = {x: [] for x in shapes}
    for i in range(3):
        A = reflection(i)
        b52, t963, u, v = triple_test(A)
        assert b52 and t963 and v
        print("sample", i, "two tetrahedra", b52, t963, "Hessian 952", v)
        d = pair_test(A)
        samples[14, 4, 1].append([d[3, 2], d[5, 0]])
        samples[13, 5, 1].append([d[5, 1], d[6, 0], octic_square(A, 4)])
        samples[11, 7, 1].append([d[6, 2], octic_square(A, 6)])
        samples[12, 6, 1].append([d[5, 2], d[6, 1], u])
    for shape, rows in samples.items():
        n = len(rows[0])
        k = 2 if shape == (12, 6, 1) else n
        minors = [minor(rows, cols) for cols in combinations(range(n), k)]
        assert all(minors)
        print(shape, rows, "minors", minors)


def counts():
    base = previous.base
    families = [(13, 5), (12, 6), (11, 5, 2), (9, 6, 3)]
    for n, shapes in [
        (18, [(11, 5, 2), (9, 6, 3)]),
        (19, [(14, 4, 1), (13, 5, 1), (11, 7, 1), (12, 6, 1), (10, 6, 3)]),
    ]:
        actual = base.schur(lambda p: Fraction(base.trace(p), base.denominator(p)), n)
        old = base.schur(previous.model, n)
        assert not set(shapes).intersection(
            base.schur(lambda p: previous.new((7, 5, 5), p), n)
        )
        new = {f: base.schur(lambda p, f=f: previous.new(f, p), n) for f in families}
        for shape in shapes:
            added = [f for f in families if shape in new[f]]
            assert all(new[f][shape] == 1 for f in added)
            gap = old[shape] + len(added) - actual[shape]
            assert gap == int(shape in ((12, 6, 1), (10, 6, 3)))
            print(shape, "old", old[shape], "added", added, "target", actual[shape])


if __name__ == "__main__":
    counts()
    roots_test()
