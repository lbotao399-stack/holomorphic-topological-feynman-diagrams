"""Graph 298. Bare factorization and the conditional endpoint by a polynomial shear."""

from argparse import ArgumentParser
from collections import Counter
from functools import lru_cache
from hashlib import sha256
from math import factorial, prod
from pathlib import Path
import gzip, json, sys

from flint import fmpq as Q, fmpq_mpoly_ctx, fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "currents"))
import weighted as pos
from cube_first import D, ROWS, TREE, SparseEngine


def det(A):
    if len(A) == 1:
        return A[0][0]
    return sum(
        (-1) ** j * v * det([w[:j] + w[j + 1 :] for w in A[1:]])
        for j, v in enumerate(A[0])
    )


def block(t):
    A = [[0] * 4 for _ in range(4)]
    for j, (a, b) in enumerate(D[:-1]):
        if a < 4:
            A[a][a] += t[j]
        if b < 4:
            A[b][b] += t[j]
        if a < 4 and b < 4:
            A[a][b] = A[b][a] = -t[j]
    adj = [
        [
            (-1) ** (i + j) * det([w[:i] + w[i + 1 :] for w in A[:j] + A[j + 1 :]])
            for j in range(4)
        ]
        for i in range(4)
    ]
    z = (t[6], t[5], 0, t[9])
    H = [sum(a * b for a, b in zip(z, row)) for row in adj]
    return det(A), adj, H


def describe(p):
    terms = sorted((tuple(map(int, x)), int(c)) for x, c in p.terms())
    return dict(
        terms=len(terms),
        degree=sum(terms[0][0]),
        positive=sum(c > 0 for x, c in terms),
        sha256=sha256(json.dumps(terms).encode()).hexdigest(),
    )


def cofactor():
    engine = SparseEngine(ROWS[298], tree=TREE, max_terms=2000000)
    ctx = fmpz_mpoly_ctx.get(tuple(f"t{j}" for j in range(13)))
    a = ctx.gens()
    t = a[:6] + (a[6] + a[10], a[7], a[8] + a[12], a[9], a[11])
    q, _, H = block(t)
    M = a[10] * (H[0] - q) + a[12] * H[2] + (a[9] + a[11]) * H[3] - a[9] * q
    n = {}
    for x, c in engine._bare.terms():
        assert tuple(x[13:]) == (0, 0, 4)
        n[tuple(map(int, x[:13]))] = int(c)
    N = ctx.from_dict(n)
    assert len(N) == len(engine._bare) == 113021
    J, r = divmod(N, M)
    assert not r and M * J == N

    def triangle(i, j, k, l, m, n):
        return (
            a[i] * (a[k] + a[l]) * a[n]
            + a[j] * a[l] * (a[m] + a[n])
            + a[l] * a[n] * (a[k] + a[m])
        )

    U = triangle(1, 2, 5, 6, 7, 8)
    V = triangle(3, 4, 9, 10, 11, 12)
    T, r = divmod(J, U * V)
    assert not r and U * V * T == J
    return [describe(p) for p in (N, M, J, U, V, T)], [
        (tuple(map(int, x)), int(c)) for x, c in J.terms()
    ]


def polynomial(terms):
    ctx = fmpq_mpoly_ctx.get(tuple(f"t{j}" for j in range(11)))
    t = ctx.gens()
    q, C, H = block(t)

    @lru_cache(None)
    def average(p, r):
        out = Counter()
        for x, c in terms:
            k = list(x[:10]) + [x[11]]
            k[6] += x[10] + 1
            k[8] += x[12] + 1
            out[tuple(k)] += Q(
                c
                * factorial(x[10] + p)
                * factorial(x[6])
                * factorial(x[12] + r)
                * factorial(x[8]),
                factorial(x[10] + x[6] + p + 1) * factorial(x[12] + x[8] + r + 1),
            )
        return ctx.from_dict(dict(out))

    xi = [(0, t[6], 1, 0), (2, t[8], 0, 1), (3, t[9] + t[10], 0, 0)]
    vv = [(t[8], 0, 1), (t[10], 0, 0)]
    r = [0] * 6
    L = 0
    for i, x, p, b in xi:
        for j, (y, c, d) in enumerate(vv, 2):
            X = average(p + c, b + d) * x * y
            r[4] += X * C[i][j]
            for k in range(4):
                z, m = divmod(H[k] * C[i][j] - H[i] * C[k][j], q)
                assert not m
                r[k] += X * z
            if i == 0:
                L += X * C[3][j]
            if i == 3:
                L += average(c, d) * y * t[9] * C[3][j]
    w = [0] * 6
    for (i, j), x in zip(D[:-1], t):
        w[i] += x * (r[i] - r[j])
        w[j] += x * (r[j] - r[i])
    assert not w[0] and not w[1] and not sum(w)
    return r[:5] + [L], w


@lru_cache(None)
def gamma(a):
    return factorial(max(0, a - 1))


def scalar(terms):
    r, W = polynomial(terms)
    strict = Counter()
    count = Counter()

    def add(t, v):
        assert pos.valid(t)
        strict[pos.integer(t)] += v

    def norm(a, c):
        return c * prod(map(gamma, a)) / 420

    def power(x):
        a = tuple(int(y) + 1 for y in x) + (7,)
        assert min(a) > 0
        return a

    for i, U in enumerate(r):
        for x, c in U.terms():
            a = power(x)
            t = pos.make(a)
            # Euler terms from differentiating the diagonal stretching of edges.
            d = sum(v for p, v in zip(D[:-1], a) if i in p) if i != 5 else 0
            s = d - [16, 16, 16, 14, 2, 14][i]
            add(t, 7 * s * norm(a, c))
            count["diagonal"] += 1
    critical = Counter()
    for i, e in ((2, 4), (4, 9), (5, 10)):
        assert set(D[e]) == {3, i}
        for x, c in W[i].terms():
            a = power(x)
            v = norm(a, c)
            b = list(a)
            b[e] -= 1
            count["derivatives" if b[e] else "faces"] += 1
            t = pos.make(b)
            if pos.valid(t):
                add(t, 7 * v)
                continue
            assert t[pos.K[3][6]] == 8 and max(t) == 8
            assert all(t[j] + t[k] + t[l] < 16 for j, k, l in pos.TRIPLES)
            count["critical"] += 1
            critical[a] += v
            if i != 5:
                out = pos.outer(t)
                left = pos.inner(t)
                for z, n in pos.difference(out, left, i, 5).items():
                    if n:
                        add(z, v * n)
                count["differences"] += 1
    assert all(v == 0 for v in critical.values())
    return (
        strict,
        dict(sorted(count.items())),
        list(map(len, r)),
        [len(W[i]) for i in (2, 4, 5)],
    )


def run(archive):
    factors, terms = cofactor()
    strict, count, r, w = scalar(terms)
    h = sha256()
    census = Counter()
    for k, n in sorted(strict.items()):
        if not n:
            continue
        t = pos.unpack(k)
        assert pos.valid(t)
        p = max(t[pos.K[4][6]], t[pos.K[5][6]])
        assert p <= 1
        census["terminal"] += 1
        census["positive" if n > 0 else "negative"] += 1
        census["unit_46_or_56"] += int(p == 1)
        line = (" ".join(map(str, t)) + " " + str(n) + "\n").encode()
        h.update(line)
        if archive:
            archive.write(line)
    return dict(
        factors=factors,
        stretch=r,
        translation=w,
        shifts=count,
        counts=dict(sorted(census.items())),
        denominator=7 * factorial(8 - 1),
        sha256=h.hexdigest(),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    a = p.parse_args()
    if a.archive:
        with gzip.open(a.archive, "wb", compresslevel=2) as f:
            s = run(f)
    else:
        s = run(None)
    print(json.dumps(s, indent=1))
