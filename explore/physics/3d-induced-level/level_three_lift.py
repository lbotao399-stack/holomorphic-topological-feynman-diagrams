"""Nonzero-level simple-pole lifts and exact ranks through the last two weights."""

from level_three import evaluate, fmpz_poly, interpolate, pivots, rows, words
import json
from collections import defaultdict
from functools import cache
from math import comb
from flint import fmpz_mat


@cache
def W(n, i=0):
    # Positive scalar jets at weight n, one pair or the triple for species i.
    if not i:
        return [((1, j), (2, n - j)) for j in range(1, n)]
    return [
        tuple(sorted(((i, j), (i, k), (3 - i, n - j - k))))
        for j in range(1, n)
        for k in range(j, n - j)
    ]


def add(w, *letters):
    return tuple(sorted(w + letters))


def rem(w, k):
    return w[:k] + w[k + 1 :]


def G(w, t):
    for k, (i, d) in enumerate(w):
        if d > t:
            yield add(rem(w, k), (i, d - t)), comb(d, t), i


def build(n, b):
    # Return partner equations, intrinsic two-ghost terms, and free one-ghost corrections.
    q = [0, 1, b]
    F = defaultdict(lambda: defaultdict(int))
    R = defaultdict(lambda: defaultdict(int))
    H = defaultdict(lambda: defaultdict(int))

    def put(tab, l, j, w, key, c):
        if l == j:
            return
        tab[min(j, l), max(j, l), w][key] += c if l < j else -c

    for i in (1, 2):
        for d in range(1, n - 2):
            for w in W(n - d, i):
                key = (i, d, w)
                for j in range(2, n):
                    for u, c, a in G(w, j):
                        F[i, d, j, u][key] += c * q[a]
                    if d > j:
                        F[i, d - j, j, w][key] -= comb(d, j) * q[i]
                for k, (a, l) in enumerate(w):
                    if a == i and d >= 2 and l >= 2:
                        put(R, l, d, rem(w, k), key, q[i])
    for j in range(2, n):
        for m in range(2, n - j - 1):
            for w in W(n - j - m):
                key = (0, m, j, w)
                for i in (1, 2):
                    for d in range(1, m):
                        F[i, d, j, add(w, (i, m - d))][key] += comb(m, d) * q[i]
                    u = add(w, (i, m))
                    for k, (a, l) in enumerate(u):
                        if a == i and l >= 2:
                            put(R, l, j, rem(u, k), key, -q[i])
                for u, c, i in G(w, 1):
                    put(R, m + 1, j, u, key, -c * q[i])
        for w in W(n - j):
            key = (5, j, w)
            for l in range(2, n):
                for u, c, i in G(w, l):
                    put(H, l, j, u, key, c * q[i])
    return [dict(T) for T in (F, R, H)]


def rank(tabs):
    data = defaultdict(lambda: defaultdict(int))
    for T in tabs:
        for i, row in T.items():
            for k, c in row.items():
                data[i][k] += c
    cols = {
        k: i for i, k in enumerate(sorted({k for row in data.values() for k in row}))
    }
    A = fmpz_mat(len(data), len(cols))
    for i, row in enumerate(data.values()):
        for k, c in row.items():
            A[i, cols[k]] = c
    return A.nrows(), A.ncols(), A.rank()


def low(n):
    d = len(words(n))
    F = rows(n)[:-1]
    I = pivots(evaluate(F, 3, d).transpose())
    J = pivots(evaluate([F[i] for i in I], 3, d))
    r = len(I)
    idx = {j: a for a, j in enumerate(J)}
    sub = [{idx[j]: c for j, c in F[i].items() if j in idx} for i in I]
    wt = [i + j for i, j, k, l in words(n)]
    shifts = [max(c.degree() - wt[j] for j, c in row.items()) for row in F]
    deg = sum(wt[j] for j in J) + sum(shifts[i] for i in I)
    p = interpolate(evaluate(sub, v, r).det() for v in range(deg + 1))
    assert p
    B = fmpz_poly([0, 1])
    allowed = [B, B + 1, B - 1]
    if n == 6:
        assert max(c.degree() for row in F for c in row.values()) <= 5
        # Clear denominators row by row to evaluate at -5/4.
        A = fmpz_mat(len(F), d)
        for i, row in enumerate(F):
            for j, c in row.items():
                A[i, j] = sum(
                    c[k] * (-5) ** k * 4 ** (5 - k) for k in range(c.degree() + 1)
                )
        assert A.rank() == r
        allowed.append(4 * B + 5)
    if n >= 7:
        allowed.extend([2 * B + 1, B + 2])
    assert all(f in allowed for f, e in p.factor()[1])
    resonance = evaluate(F, -2, d).rank()
    assert resonance == r - int(n == 8)
    upper = 0
    if r < len(F):
        upper = sum(sorted(wt)[-r - 1 :]) + sum(sorted(shifts)[-r - 1 :])
        for v in range(upper + 1):
            assert evaluate(F, v, d).rank() <= r
    assert d - r == [12, 17, 20, 20, 17, 13][n - 3]
    return dict(
        m=n,
        matrix=[len(F), d],
        rank=r,
        resonant_rank=resonance,
        witness_bound=deg,
        witness_factors=str(p.factor()[1]),
        larger_minor_bound=upper or None,
    )


def sharp():
    # Append the h_1^8 row and exhibit a minor of rank one above the
    # generic unaugmented rank. The four roots left after excluding 0, +/-1
    # are covered by the direct degree-seven/eight tests in level_three.py.
    F = rows(8)
    d = len(words(8))
    I = pivots(evaluate(F, 3, d).transpose())
    J = pivots(evaluate([F[i] for i in I], 3, d))
    assert len(I) == len(J) == 83
    idx = {j: a for a, j in enumerate(J)}
    sub = [{idx[j]: c for j, c in F[i].items() if j in idx} for i in I]
    weights = [i + j for i, j, k, l in words(8)]
    deg = sum(
        max(c.degree() - weights[J[j]] for j, c in row.items()) for row in sub
    ) + sum(weights[j] for j in J)
    assert deg == 122
    p = interpolate(evaluate(sub, v, 83).det() for v in range(deg + 1))
    B = fmpz_poly([0, 1])
    factor = (
        B**44
        * (B - 2)
        * (2 * B - 1)
        * (2 * B + 1) ** 2
        * (B + 2) ** 2
        * (B - 1) ** 9
        * (B + 1) ** 22
    )
    assert p and p * factor[factor.degree()] == factor * p[p.degree()]
    return dict(m=8, rank=83, witness_bound=deg, witness_factors=str(p.factor()[1]))


def lift(n):
    # Every entry is affine in b. Check one more point than the
    # degree bound for each forbidden minor.
    target = {11: 163, 12: 244}[n]
    for v in range(target + 2):
        assert rank(build(n, v))[2] <= target
    examples = []
    for v in [3, -2]:
        F, R, H = build(n, v)
        first = rank([F])
        last = rank([H])
        full = rank([F, R, H])
        assert first[2] + last[2] == full[2] == target - int(n == 12 and v == -2)
        examples.append(dict(b=v, partner=first, free_ghost=last, combined=full))
    return dict(n=n, maximum=target, samples=target + 2, examples=examples)


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                low=[low(i) for i in range(3, 9)],
                sharp=sharp(),
                lifts=[lift(n) for n in (11, 12)],
            ),
            indent=2,
        )
    )
