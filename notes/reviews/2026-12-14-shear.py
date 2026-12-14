"""Independent conditional shear from signed complementary Laplacian minors."""

import gzip, itertools as it, json, sys, math, hashlib
from pathlib import Path
from collections import Counter
from flint import fmpq as F, fmpq_mpoly_ctx

here = (
    Path(__file__).resolve().parents[2]
    / "explore/circuit-general/bulk3-angular/cube/shears"
)
receipt = json.loads((here / "shear.json").read_text())
Q = fmpq_mpoly_ctx.get(tuple("t" + str(i) for i in range(11)))
t = Q.gens()
D = (
    (2, 0),
    (0, 1),
    (1, 2),
    (3, 0),
    (2, 3),
    (4, 1),
    (0, 4),
    (1, 5),
    (5, 2),
    (3, 4),
    (5, 3),
    (4, 5),
)
E = list(it.combinations(range(7), 2))
J = [
    [(E.index(tuple(sorted((i, j)))) if i != j else None) for j in range(7)]
    for i in range(7)
]
K = [J[i][j] for i, j in D]
S = [tuple([J[a][b], J[b][c], J[c][a]]) for a, b, c in it.combinations(range(7), 3)]
L = [[0] * 5 for i in range(5)]
for (a, b), x in zip(D, t):
    for i, j in ((a, b), (b, a)):
        if i < 5:
            L[i][i] += x
        if i < 5 and j < 5:
            L[i][j] -= x


def minor(i, j):
    # signed complementary determinant, lists ordered as rows and columns of inverse
    if len(set(i)) < len(i) or len(set(j)) < len(j):
        return 0
    rows = [z for z in range(5) if z not in j]
    cols = [z for z in range(5) if z not in i]
    sign = lambda a: (-1) ** sum(x > y for x, y in it.combinations(a, 2))
    return sign(j + rows) * sum(
        sign(i + list(v)) * math.prod(L[a][b] for a, b in zip(rows, v))
        for v in it.permutations(cols)
    )


def poly(records):
    f = [(0, t[6], 1, 0), (2, t[8], 0, 1), (3, t[9] + t[10], 0, 0)]
    g = [(2, t[8], 0, 1), (3, t[10], 0, 0)]

    def B(a, b):
        u = Counter()
        for e, c in records:
            r = list(e[:10]) + [e[11]]
            r[6] += e[10] + 1
            r[8] += e[12] + 1

            def beta(j, k, h):
                return F(1, math.comb(e[j] + e[k] + h, e[j]) * (e[j] + e[k] + h + 1))

            u[tuple(r)] += c * beta(6, 10, a) * beta(8, 12, b)
        return Q.from_dict(dict(u))

    # r from rank two minors, translations from rank one only.
    for h in range(6):
        v = 0
        for i, x, p, q in f:
            for j, y, r, s in g:
                if h == 5:
                    if i == 2:
                        continue
                    if i == 3:
                        x = t[9]
                    w = minor([3, 4], [j, 4])
                else:
                    w = minor([i, h], [j, 4]) if h != 4 else minor([i, 4], [j, 4])
                v += B(p + r, q + s) * x * y * w
        assert len(v) == receipt["stretch"][h]
        z = -[16, 16, 16, 14, 2, 14][h] * v
        for e, pair in enumerate(D[:-1]):
            if h in pair and h != 5:
                z += (v * t[e]).derivative(e)
        yield -1, z
    for h in (2, 4, 5):
        v = 0
        for i, x, p, q in f:
            for j, y, r, s in g:
                w = (
                    -minor([i], [4])
                    if h == 2 and j == 2
                    else (
                        0
                        if h == 2
                        else (
                            minor([i], [j])
                            if h == 4
                            else minor([i], [4]) - minor([i], [j])
                        )
                    )
                )
                v += B(p + r, q + s) * x * y * w
        assert len(v) == receipt["translation"][(2, 4, 5).index(h)]
        yield h, v


def strict(v):
    return max(v) < 8 and all(v[a] + v[b] + v[c] < 16 for a, b, c in S)


def finish(t):
    for i in range(6):
        t[J[i][6]] = 16 - sum(t[J[i][j]] for j in range(6) if i != j)
    assert sum(t) == 56
    return t


def lift(a):
    t = [0] * 21
    for k, q in zip(K, a):
        t[k] = q
    return finish(t)


def action():
    for a, b in it.product([0, 1], repeat=2):
        v = list(range(6))
        if a:
            v[0], v[2] = 2, 0
            v[4], v[5] = 5, 4
        if b:
            v[1], v[3] = 3, 1
        yield [J[v[i]][v[j]] for i, j in it.combinations(range(6), 2)]


ac = list(action())


def key(t):
    return min(bytes(t[j] + 7 for j in e) for e in ac)


def final(records):
    G = lambda a: math.prod(math.factorial(k - 1) for k in a)
    crit = Counter()
    out = Counter()
    pairs = 0
    for h, p in poly(records):
        for e, c in p.terms():
            a = [int(k) + 1 for k in e] + [7]
            c = F(c) * G(a) / 420
            b = a.copy()
            if h != -1:
                b[{2: 4, 4: 9, 5: 10}[h]] -= 1
            t = lift(b)
            if strict(t):
                out[key(t)] += 7 * c
            else:
                assert t[J[3][6]] == 8
                crit[bytes(a)] += c
                if h == 5:
                    continue
                pairs += 1
                for k, i, r in ((5, h, -1), (h, 5, 1)):
                    p = a.copy()
                    p[{2: 4, 4: 9, 5: 10}[k]] -= 1
                    t = lift(p)
                    for j in (0, 1, 2, 4, 5):
                        if j == i or J[3][j] not in K:
                            continue
                        z = t.copy()
                        z[J[3][j]] += 1
                        z[J[i][j]] -= 1
                        out[key(z)] -= r * c * a[K.index(J[3][j])]
    assert not any(crit.values())
    n = high = 0
    digest = hashlib.sha256()
    for v in sorted(out):
        c = out[v]
        if not c:
            continue
        t = [0] * 21
        for i, j in zip(ac[0], v):
            t[i] = j - 7
        finish(t)
        assert strict(t)
        n += 1
        high += max(t[J[4][6]], t[J[5][6]]) > 0
        digest.update((" ".join(map(str, t)) + " " + str(c) + "\n").encode())
    ans = dict(differences=pairs, terms=n, high=high, sha256=digest.hexdigest())
    print(json.dumps(ans, indent=2))
    assert (
        digest.hexdigest() == receipt["sha256"]
        and pairs == 30224
        and n == 166306
        and high == 42489
    )


if __name__ == "__main__":
    if len(sys.argv) > 1:
        records = [json.loads(z) for z in gzip.open(sys.argv[1])]
    else:
        sys.path.insert(0, str(here))
        import shear

        records = shear.cofactor()[1]
    assert (
        hashlib.sha256(json.dumps(sorted(records)).encode()).hexdigest()
        == receipt["factors"][2]["sha256"]
    )
    final(records)
