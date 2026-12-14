"""Dual spectral intersections by quotient multiplication and simplex evaluation."""

from flint import (
    fmpq_mpoly_ctx as C,
    fmpq_mat as M,
    fmpz_poly as Z,
    fmpz as ZZ,
    nmod_poly as V,
    nmod_mat as N,
)
from itertools import combinations
from collections import Counter
from functools import lru_cache
from importlib import import_module
from math import lcm, gcd
from hashlib import sha256
import json, sys

p = import_module("2026-12-14-z5-path")
x, y, z = C.get(("x", "y", "z")).gens()


def source(i):
    a = p.read(i)
    return [M([p.coeff(c) for c in v]) for v in a["currents"]], p.coeff(a["bare"])


def convert(B):
    w = M(B + [[int(i == j) for j in range(5)] for i in range(len(B), 5)]).inv()
    return M([r[len(B) :] for r in w.tolist()])


def det(R):
    if len(R) == 1:
        return R[0][0]
    return sum(
        (-1) ** j * t * det([v[:j] + v[j + 1 :] for v in R[1:]])
        for j, t in enumerate(R[0])
    )


def system(A):
    X = [[sum(a * b for a, b in zip(row, [x, y, z])) for row in r.tolist()] for r in A]
    return [det(S) for S in combinations(X, len(X[0]))]


def homogeneous(h):
    return [(k, n - k, h - n) for n in range(h + 1) for k in range(n + 1)]


def powers(t):
    return [(k, n - k) for n in range(t, -1, -1) for k in range(n + 1)]


def norm(a):
    b = lcm(*(int(v.q) for v in a))
    c = [int(v * b) for v in a]
    d = gcd(*c)
    return [v // d for v in c]


def alg(polys, d, size):
    # Use y=1. Reduce through degree five by exact row reduction.
    L = powers(5)
    W = []
    for r in polys:
        A = {(a, c): v for (a, b, c), v in r.to_dict().items()}
        for i, j in powers(5 - d):
            W.append([A.get((a - i, c - j), 0) for a, c in L])
    H, k = M(W).rref()
    assert k == len(L) - size
    H = H.tolist()[:k]
    J = [next(j for j, t in enumerate(r) if t) for r in H]
    assert J[:6] == list(range(6))
    free = [i for i in range(len(L)) if i not in J]
    V = [[int(i == j) for j in free] for i in range(len(L))]
    for i, t in zip(J, H):
        V[i] = [-t[j] for j in free]
    X, Z0 = [
        M([V[L.index((L[i][0] + u, L[i][1] + v))] for i in free])
        for u, v in ((1, 0), (0, 1))
    ]
    assert X * Z0 == Z0 * X
    # Every monomial through degree five has the predicted remainder.
    # In particular 1 is cyclic and every generator annihilates 1.
    for k, (a, b) in enumerate(L):
        if a + b < 5:
            assert M([V[k]]) * X == M([V[L.index((a + 1, b))]])
            assert M([V[k]]) * Z0 == M([V[L.index((a, b + 1))]])
    f = Z(norm(X.charpoly().coeffs()))
    assert f.degree() == size and not f.gcd(f.derivative()).degree()
    return f


def patterns(f, tests=()):
    n = f.degree()
    seen = {}
    for a in tests or range(3, 800, 2):
        if not ZZ(a).is_prime() or not f[n] % a:
            continue
        P = V([int(j % a) for j in f], a)
        ls = sorted(F.degree() for F, e in P.factor()[1])
        if sum(ls) < n:
            continue
        if len(ls) == 1:
            seen.setdefault(0, [a, ls])
        elif ls == [1, n - 1]:
            seen.setdefault(1, [a, ls])
        elif [i for i in ls if not i % 2] == [2]:
            seen.setdefault(2, [a, ls])
        if len(seen) == 3:
            return [seen[i] for i in range(3)]
    raise ValueError((n, seen))


def decic(A, K):
    B = convert([K])
    R = [(v * B).entries() for v in A]
    T, k = M(R).transpose().rref()
    assert k == 5
    J = [next(i for i, a in enumerate(v) if a) for v in T.tolist()[:k]]
    f = alg(system([(A[i] * B).transpose() for i in J]), 4, 10)
    return f, patterns(f)


def pair(A, B, key):
    W = convert([A[1], B[1]])
    L = [[V[i] * W for i in (0, 1, 3)] for V, K in (A, B)]
    f = alg([system(X)[0] for X in L], 3, 9)
    assert p.m.digest(list(map(str, f))) == key["sha256"]
    Q = system(L[0] + L[1])
    H = M([[v.to_dict().get(k, 0) for k in homogeneous(3)] for v in Q]).rank()
    assert H == 10
    return f, H, patterns(f)


def signrank(f):
    rows = [r.discriminant() for r in f]
    piv = {}
    k = 1000003
    while len(piv) < len(rows):
        while not ZZ(k).is_prime():
            k += 2
        cols = [pow(int(d % k), (k - 1) // 2, k) for d in rows]
        if all(cols):
            v = sum(int(r == k - 1) << i for i, r in enumerate(cols))
            while v and (s := v.bit_length()) in piv:
                v ^= piv[s]
            if v:
                piv[v.bit_length()] = v
        k += 2
        assert k < 1010000
    return [len(piv), k - 2]


def spectrum(doc):
    ids = doc["indices"]
    allrows = {i: source(i) for i in ids}
    q = import_module("2026-12-14-z5-side-joint")
    funcs = []
    ranks = Counter()
    real = Counter()
    h = sha256()
    for i in ids:
        f, w = decic(*allrows[i])
        assert q.count(f)>0
        funcs.append(f)
        h.update(str([i, w]).encode())
    for (i, j), key in zip(combinations(ids, 2), doc["pairs"], strict=True):
        assert key["pair"] == [i, j]
        f, H, w = pair(allrows[i], allrows[j], key)
        funcs.append(f)
        h.update(str([i, j, w]).encode())
        n = q.count(f)
        assert n == key["real"]
        ranks[H] += 1
        real[n] += 1
    return dict(
        directions=sorted(ranks.items()),
        real=sorted(real.items()),
        sign=signrank(funcs),
        frobenius=h.hexdigest(),
    )


prime = 1000000009
from math import prod


@lru_cache(None)
def points(n, d):
    if n == 1:
        return [(1,)]
    return [(i, *s) for i in range(d + 1) for s in points(n - 1, d - i)]


@lru_cache(None)
def factors(n, d):
    return [
        [prod(a[i] for i in e) % prime for a in points(n, d)]
        for e in combinations_with_replacement(range(n), d - 3)
    ]


from itertools import combinations_with_replacement


def dual(A, W, d):
    n = W.ncols()
    rows = []
    for v in A:
        rows.extend(
            [int(x.p) * pow(int(x.q), -1, prime) % prime for x in r]
            for r in (v * W).tolist()
        )
    values = (N(points(n, d), prime) * N(rows, prime).transpose()).tolist()

    @lru_cache(None)
    def minors(I):
        out = []
        for r in values:
            a, b, c = r[3 * I[0] : 3 * I[0] + 3]
            e, f, g = r[3 * I[1] : 3 * I[1] + 3]
            h, i, j = r[3 * I[2] : 3 * I[2] + 3]
            out.append(
                int(a * (f * j - g * i) - b * (e * j - g * h) + c * (e * i - f * h))
            )
        return out

    def table(labels):
        for I in combinations(sorted(labels), 3):
            v = minors(I)
            for t in factors(n, d):
                yield [(x * y) % prime for x, y in zip(t, v)]

    return table


def test(A, B, U, V):
    R = list(A(U)) + list(B(V))
    assert N(R, prime).rank() == len(R[0])


def count(doc):
    ids = doc["indices"]
    F = {i: source(i) for i in ids}
    T = doc["labels"]
    pad = []
    for w in (7, 8):
        for I in combinations(range(16), w):
            if all(p.padded(i, I) for i in ids):
                assert w == 8
                pad.append(I)
    assert pad == list(map(tuple, doc["padded"]))
    un = {i: dual(F[i][0], convert([]), 5) for i in ids}
    for i, j in combinations(ids, 2):
        A, B = F[i][0], F[j][0]
        W = convert([F[i][1], F[j][1]])
        for n, pairs in [(3, [(5, 0), (0, 5)]), (5, [(4, 3), (3, 4)])]:
            a, b = dual(A, W, n), dual(B, W, n)
            for r, s in pairs:
                test(a, b, T[:r], T[:s])
        a, b = dual(A, W, 4), dual(B, W, 4)
        for I in pad:
            test(a, b, I, I)
        test(a, b, T[:4], T[:4])
        for u, v in ((i, j), (j, i)):
            J = convert([F[u][1]])
            X, Y = F[u][0], F[v][0]
            for n, P in [(3, [(0, 6)]), (5, [(3, 5), (4, 4), (5, 3)])]:
                x, y = dual(X, J, n), dual(Y, J, n)
                for r, s in P:
                    test(x, y, T[:r], T[:s])
            for r, s in ((6, 3), (5, 4)):
                test(un[u], un[v], T[:r], T[:s])
    return dict(
        sets=len(pad),
        prime=prime,
        certificates=(len(pad) + 17) * len(ids) * (len(ids) - 1) // 2,
    )


if __name__ == "__main__":
    doc = json.loads((p.d / "pair_orbits.json").read_bytes())
    print(json.dumps(dict(spectra=spectrum(doc), budget=count(doc)), indent=1))
