"""Exact mixed area moments on an original sixth-order assignment."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from collections import Counter
from math import prod, factorial
from functools import lru_cache
import strand_bypass as bp


@lru_cache(None)
def survive(u, v):
    row = [Q(1), Q(0), Q(0), Q(0)]
    for a, i, r, x in bp.mixture(u):
        for b, j, s, y in bp.mixture(v):
            p, q = bp.compare(a, r, b, s, i * j)
            row[0] -= x * y * p
            m = i * j
            for k, prime in enumerate([2, 3, 5], 1):
                while m % prime == 0:
                    row[k] -= x * y * q
                    m //= prime
            assert m == 1
    return tuple(row)


def role(P, E, F):
    vals = []
    for i in range(7):
        m = sum((P[e] >> i) & 1 for e in E)
        n = sum((P[e] >> i) & 1 for e in F)
        assert m <= 1 and m * n == 0
        vals.append(0 if m else n or 7)
    return vals


def matrix(edges, c, d, X, Y):
    pairs = list(product(range(7), repeat=2))
    z = Counter({k: -2 for k in pairs})
    for v in range(14):
        e, f = [j for j, t in enumerate(edges) if v in t][:2]
        s = (-1) ** (((c ^ d) >> e ^ (c ^ d) >> f) & 1)
        row = {
            (i, j): ((X[e] >> i) & (Y[f] >> j) & 1)
            - s * ((X[f] >> i) & (Y[e] >> j) & 1)
            for i, j in pairs
        }
        if sum(row.values()) < 0:
            row = {k: -v for k, v in row.items()}
        z.update(row)
    return {k: v for k, v in z.items() if v}


def delta(t, r):
    mult = prod(factorial(k) for k in Counter(t).values())
    vals = Counter(r)
    vals.update(r[i] for i in t)
    return tuple(vals[i] for i in range(7)), mult


def value(k, C, roles):
    moments = Counter()
    for pairs in combinations_with_replacement(C, k):
        denom = prod(factorial(n) for n in Counter(pairs).values())
        h = prod(C[e] for e in pairs) * factorial(k) // denom
        u, m = delta([i for i, j in pairs], roles[0])
        v, n = delta([j for i, j in pairs], roles[1])
        moments[u, v] += h * m * n
    ans = [Q(0) for _ in range(4)]
    for (u, v), h in moments.items():
        vals = survive(u, v)
        for i, x in enumerate(vals):
            ans[i] += x * h
    return [f * Q(factorial(6), factorial(6 + k)) ** 2 for f in ans]


def strand(edges, code, source, sink):
    T, H = zip(*(e if (code >> i) & 1 else e[::-1] for i, e in enumerate(edges)))
    incoming = [[j for j, t in enumerate(H) if t == i] for i in range(14)]
    outgoing = [[j for j, t in enumerate(T) if t == i] for i in range(14)]
    assert [i for i, r in enumerate(incoming) if not r] == [source]
    assert [i for i, r in enumerate(outgoing) if not r] == [sink]
    order = [source]
    ready = set()
    paths = {}
    for i in order:
        blocks = sum((paths[e] for e in incoming[i]), []) if i != source else [0]
        out = outgoing[i]
        if not out:
            break
        for j, e in enumerate(out):
            # First split choice keeps the initial piece of the first strand.
            keep = blocks[:1] if not j and len(out) == 2 else blocks
            paths[e] = [x | (1 << e) for x in keep]
            ready.add(e)
            if all(k in ready for k in incoming[H[e]]):
                order.append(H[e])
    assert len(order) == 14 and order[-1] == sink and len(blocks) == 7
    leg = [sum(1 << i for i, k in enumerate(blocks) if k >> j & 1) for j in range(19)]
    reach = [{i} for i in range(14)]
    for i in reversed(order):
        for e in outgoing[i]:
            reach[i] |= reach[H[e]]
    nesting = {
        (i, j)
        for i, j in product(range(19), repeat=2)
        if i != j and T[j] in reach[T[i]] and H[i] in reach[H[j]]
    }
    return leg, nesting


def sets(A):
    from itertools import combinations

    for size in range(1, len(A) + 1):
        yield from combinations(sorted(A), size)


def key(labels):
    return sum(8**i for i in labels if i < 7)


def parity(t):
    return (-1) ** sum(x > y for i, x in enumerate(t) for y in t[i + 1 :])


def pairing(t):
    if not t:
        yield ()
        return
    for i, y in enumerate(t[1:], 1):
        for p in pairing(t[1:i] + t[i + 1 :]):
            yield (t[0], y) + p


def physical(c, d, X, Y, C):
    from sympy import Matrix, diag, ones, zeros
    from itertools import permutations

    lengths = [11, 200, 3, 3, 32, 13, 18, 3, 46, 54, 11, 7, 7, 106, 1, 37, 55, 8, 3]
    paths = [
        Matrix(
            [
                [(1 if code >> e & 1 else -1) * (x >> j & 1) for j in range(7)]
                for e, x in enumerate(masks)
            ]
        )
        for code, masks in [(c, X), (d, Y)]
    ]
    P = paths[0]
    R = Matrix.hstack(*(P[:, i] - P[:, 0] for i in range(1, 7))).T
    basis = R.rref()[1]
    assert len(basis) == 6 and abs(R[:, basis].det()) == 1
    masses = []
    jac = []
    for Z in paths:
        m = (Z.T * diag(*lengths) * Z).adjugate() * ones(7, 1)
        assert min(m) > 0
        jac.append(R * diag(*(Z * m)))
        masses.append(m)
    J = Matrix.vstack(*jac)
    assert J * Matrix(lengths) == zeros(12, 1)
    cols = J.rref()[1]
    assert len(cols) == 12 and 18 not in cols
    # Lift the remaining six coordinate directions on t_18 fixed.
    G = R * diag(*lengths) * R.T
    U = G.det()
    det = J[:, cols].det()
    inverse = J[:, cols].inv()
    tangents = []
    for k in range(18):
        if k in cols:
            continue
        x = zeros(19, 1)
        x[k] = 1
        for i, v in zip(cols, -inverse * J[:, k]):
            x[i] = v
        assert J * x == zeros(12, 1)
        tangents.append(R * diag(*x) * R.T)
    assert len(tangents) == 6
    I = G.inv()
    W = {
        (i, j): tangents[i] * I * tangents[j] - tangents[j] * I * tangents[i]
        for i in range(6)
        for j in range(i + 1, 6)
    }
    # Pair the six form indices, then shuffle ordered tangent pairs.
    pf = 0
    for a in pairing(tuple(range(6))):
        for b in permutations(range(6)):
            if any(b[j] > b[j + 1] for j in [0, 2, 4]):
                continue
            pf += (
                parity(a)
                * parity(b)
                * prod(W[b[j], b[j + 1]][a[j], a[j + 1]] for j in [0, 2, 4])
            )
    assert pf != 0
    norm = prod(sum(m) for m in masses)
    area = sum(v * masses[0][i] * masses[1][j] for (i, j), v in C.items()) / norm
    assert area < 0
    return dict(
        lengths=lengths,
        masses=[list(map(int, m)) for m in masses],
        area=str(area),
        basis=basis,
        pivots=cols,
        U=int(U),
        tangent_pf=str(pf),
        absolute_times_8_sqrt_U=str(abs(pf * det) / (norm**6 * U**2)),
    )


def run():
    from sympy import Matrix

    graph = 3871
    task = 8471
    folder = bp.here.parent / "paired"
    line = (folder / "pending.jsonl").read_text().splitlines()[task]
    i, w, weights = bp.json.loads(line)
    assert (
        i == graph
        and w == [0, 1, 2, 3]
        and dict(weights) == {0: "192", 2: "408", 4: "8"}
    )
    G = bp.path.sweep.b.sc.GRAPHS[i]
    assert G["core"] == 59
    rows = list(bp.path.sweep.gen(task, G, w))
    idx, *p = map(int, rows[0].split())
    edges = list(zip(p[::2], p[1::2]))
    c = 100787
    d = 250838
    ny = 2 + int(rows[1])
    assert f"{c} 1 -1" in rows[2:ny] and f"{d} 1 0" in rows[ny + 1 :]
    X, M = strand(edges, c, 10, 11)
    Y, N = strand(edges, d, 12, 13)
    R = {(e, f) for e, f in M if (f, e) in N}
    options = []
    E = (15,)
    F = (1, 5, 13, 16, 17)
    for A in sets({e for e, f in R}):
        for B in sets({f for e, f in R if all((q, f) in R for q in A)}):
            U = role(X, A, B)
            V = role(Y, B, A)
            g, h = sorted([key(U), key(V)])
            prob = bp.probability(g, h)
            options.append((prob, A, B))
    V = role(Y, F, E)
    U = role(X, E, F)
    assert (key(U), key(V)) == (33865, 13)
    prob = bp.probability(13, 33865)
    assert (prob, E, F) in options
    C = matrix(edges, c, d, X, Y)
    assert sum(C.values()) == 44 and min(C.values()) < 0
    A = [value(j, C, (U, V)) for j in range(4)]
    det = Matrix(A).det()
    assert det != 0
    return dict(
        graph=graph,
        physical=physical(c, d, X, Y, C),
        assignment=task,
        weights=weights,
        edges=edges,
        codes=[c, d],
        masks=[X, Y],
        sets=[E, F],
        roles=[U, V],
        bypasses=len(options),
        stronger=sum(x > prob for x, y, z in options),
        tied=sum(x == prob for x, y, z in options),
        excluded_millionths=prob,
        moments=[list(map(str, row)) for row in A],
        determinant=str(det),
    )


if __name__ == "__main__":
    print(bp.json.dumps(run(), indent=2))
