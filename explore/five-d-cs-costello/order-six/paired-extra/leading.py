"""A collected extremal coefficient in the sextic column and its period seed."""

from collections import Counter, defaultdict
from functools import cache
from fractions import Fraction as Q
from itertools import combinations
from math import factorial, isqrt
import json
from flint import fmpz_mat
from periods import (
    Core,
    LABELS,
    GRAPHS,
    IDX,
    FREE,
    FOUR,
    multiply,
    parity,
    moments,
    chains,
    endpoints,
)


def sides(c):
    E = c.edges
    rows = {}
    for K in c.det:
        for e in FREE:
            if e not in K:
                L = [E[j] for j in IDX if j not in K and e != j]
                U = {E[e][0]}
                for t in range(9):
                    for a, b in L:
                        if a in U or b in U:
                            U.add(a)
                            U.add(b)
                assert E[e][1] not in U
                rows[K, e] = tuple(int(i in U) for i in range(10))
    return rows


def pairrows(c):
    rows = {}
    for D in combinations(IDX, 5):
        values = {
            i: c.det[tuple(sorted(D + (i,)))] * parity(D + (i,))
            for i in FREE
            if tuple(sorted(D + (i,))) in c.det
        }
        for i, j in combinations(values, 2):
            rows[D, i, j] = values[i] * values[j]
    for i, j in combinations(FREE, 2):
        assert sum(v for (D, k, l), v in rows.items() if (k, l) == (i, j)) == c.J[i][j]
    return rows


def panel(c, labels):
    S = sides(c)
    B = pairrows(c)
    tree = {}
    test = {}
    for i, w, q in labels:
        p = chains(i)
        marks = [(e, j - 10, w[j - 10]) for e, path in enumerate(p) for j in path[1:-1]]
        x, y = ([m for m in marks if m[2] // 2 == k] for k in range(2))
        m1, m2 = [tuple(j[0] for j in x0) for x0 in (x, y)]
        for m in m1, m2:
            if m not in tree:
                a, b = c.edges[m[0]]
                d, f = c.edges[m[1]]
                L = defaultdict(list)
                for (K, e), s in S.items():
                    v = (s[b] - s[f], s[a] - s[b], s[f] - s[d])
                    if any(v):
                        L[e].append((K, v))
                tree[m] = L
        den, tab = moments(x, y)
        signs = []
        for K, d in c.det.items():
            if 14 in K:
                continue
            rem = tuple(x for x in FREE if x not in K)
            for I in combinations(rem, 4):
                J = tuple(j for j in rem if j not in I)
                det = c.det.get(tuple(sorted(I + m1)), 0) * c.det.get(
                    tuple(sorted(J + m2)), 0
                )
                if not det:
                    continue
                det *= d * parity(K + I + J) * parity(I + m1) * parity(J + m2)
                signs.append((I, J, K, det))
        sigma = c.signed_orientation(i) * parity([a[1] for a in x + y])
        test[i, tuple(w)] = (m1, m2, den, tab, signs, sigma)
    W = defaultdict(list)
    for (D, k, l), v in B.items():
        W[k, l].append((D, v))
    return S, W, tree, test


def evaluate(c, P, w):
    S, W, tree, test = P
    vals = {K: sum(w[j] for j in K) for K in c.det}
    u = min(vals.values())
    h = {p: min((sum(w[t] for t in D), v) for D, v in L) for p, L in W.items() if L}

    @cache
    def met(K):
        if not K:
            return 0, 1
        scores = Counter()
        for l in range(1, len(K)):
            t, v = h[K[0], K[l]]
            p, r = met(K[1:l] + K[l + 1 :])
            scores[t + p] += v * r
        k = min(scores)
        return k, scores[k]

    pos = {
        m: {e: min((vals[K], v) for K, v in L) for e, L in v0.items()}
        for m, v0 in tree.items()
    }
    ans = {}
    for key, (a, b, den, tab, signs, sigma) in test.items():
        minv = None
        coeff = 0
        n = 0
        x, y = pos[a], pos[b]

        def one(z, L):
            return sum(z[l][0] for l in L)

        cx = {I: one(x, I) for I in FOUR if all(j in x for j in I)}
        cy = {I: one(y, I) for I in FOUR if all(j in y for j in I)}
        for I, J, K, d in signs:
            if I not in cx or J not in cy:
                continue
            k, hv = met(K)
            k += cx[I] + cy[J]
            if minv is not None and k > minv:
                continue
            if minv is None or k < minv:
                minv = k
                coeff = 0
                n = 0
            A = multiply(x[l][1] for l in I)
            B = multiply(y[l][1] for l in J)
            coeff += (
                hv
                * d
                * sum(
                    sum(A[j] * v for j, v in g) * sum(B[j] * v for j, v in y1)
                    for g, y1 in tab
                )
            )
            n += 1
        cost = minv - 6 * u + sum(w[j] for j in a + b) - w[14]
        ans[key] = cost, Q(-sigma * coeff, 8 * den), n
    return ans


def pi_bounds():
    # 16 atan(1/5) - 4 atan(1/239), adjacent alternating partial sums.
    def atan(d):
        n = 120
        low = sum(Q((-1) ** i, (2 * i + 1) * d ** (2 * i + 1)) for i in range(n))
        return low, low + Q(1, (2 * n + 1) * d ** (2 * n + 1))

    a, b = atan(5)
    c, d = atan(239)
    return 16 * a - 4 * d, 16 * b - 4 * c


def seed(c, x):
    # Rows use full pole, first 14 edge indices.
    trees = sorted(c.det)
    selected = [
        215,
        231,
        375,
        382,
        390,
        402,
        432,
        492,
        699,
        703,
        738,
        760,
        980,
        1036,
        1118,
    ]
    j = 217
    A = fmpz_mat([[1] + [int(e in s) for e in FREE] for s in trees])
    B = fmpz_mat([A.tolist()[i] for i in selected])
    assert abs(B.det()) == 1
    assert (fmpz_mat([[1] * 15]) * B).tolist() == [[15] + [2 * a for a in x[:-1]]]
    X = A * B.inv()
    largest = max(abs(v) for row in X.tolist() for v in row)
    assert largest == 12
    special = [int(k) for k in X.tolist()[j]]
    assert sorted(special) == [-1] + [0] * 12 + [1, 1]
    assert 2 ** (48 * 256) <= (factorial(16) + 2) ** 1024
    relative = Q((len(trees) - 16) * 5**15, 4**256)
    assert relative < Q(1, 2**460)
    a, b = pi_bounds()
    tol = 10**170
    lo = isqrt(3 * tol**2)
    low = 128 * a**7 / 135135 * (Q(4 * tol, 3 * (lo + 1)) - relative)
    high = 128 * b**7 / 135135 * Q(4 * tol, 3 * lo)
    scale = 10**130
    n = low * scale // 1
    assert n < low * scale < high * scale < n + 1
    return dict(
        basis=selected,
        extra=j,
        new_row=special,
        max_abs=int(largest),
        seed_1_over_4_times_10_130=[n, n + 1],
    )


def run():
    labels = [
        x for x in LABELS if GRAPHS[x[0]]["core"] == 26 and any(k == 6 for k, q in x[2])
    ]
    c = Core(endpoints(101))
    P = panel(c, labels)
    p = [12, 0, 5, 11, 3, 14, 1, 10, 2, 13, 7, 4, 9, 8, 6]
    w = [100**k for k in p]
    ans = evaluate(c, P, w)
    first = min(z[0] for z in ans.values())
    coeff = 0
    for i, v, q in labels:
        k, t, n = ans[i, tuple(v)]
        if k == first:
            coeff += t * Q(dict(q)[6])
    assert coeff == -Q(1, 17280)
    power = [first // j % 100 for j in w]
    assert max(power) <= 6 and sum(power) == 30
    return dict(
        core=26,
        cotrees=len(c.det),
        slot_order=p,
        first_rows=[[i, v, z, str(t), n] for (i, v), (z, t, n) in ans.items()],
        powers=power,
        coefficient=str(coeff),
        seed=seed(c, [a + 1 for a in power]),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
