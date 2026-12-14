"""A modular perimeter pole at every source-adjacent star in 63 residual cases."""

import json
from collections import Counter
import networkx as nx
import scalar
from routes import gaps, build, ROWS, reductions, suppress
from transport import Graph
from bulk3_periods import current_minor, tree_flow
from types import SimpleNamespace
from flint import nmod_mat
from itertools import product

p = 1000000009
r = 347268904
assert 5 * r * r % p == 3


def linear(i):
    """Coefficient matrices of the homogeneous numerator, up to a nonzero constant."""
    src = [[0] * 3 for _ in range(8)] + [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1] * 3]
    g = Graph(12, ROWS[i]["edges"])
    tree = g.spanning_tree()
    proxy = SimpleNamespace(n=5, N=16, C=g.cycle_matrix(tree))
    flow = [[int(x) for x in row] for row in tree_flow(g, src, tree)]

    def matrix(M, ctx):
        maps = []
        for j in range(16):
            pt = [int(i == j) for i in range(16)]
            maps.append(
                nmod_mat([[int(f(*pt)) if f else 0 for f in rr] for rr in M], p)
            )
        d.extend(maps)
        return ctx.constant(0)

    d = []
    current_minor.numerator(proxy, src, flow, determinant=matrix)
    assert len(d) == 16 and all(v.nrows() == v.ncols() == 24 for v in d)
    return d


grid = nmod_mat([[pow(z, u, p) for u in range(25)] for z in range(25)], p).inv()


def radial(i, paths, arm, trials, n):
    """Evaluate the reflected coefficient at a nonsingular zero of the exterior polynomial."""
    G = Graph(12, ROWS[i]["edges"])
    C = G.cycle_matrix()
    cycle = nmod_mat([[row[e[0]] for _, _, e in paths] for row in C], p)

    def U(t):
        return int(
            (
                nmod_mat(
                    [[int(z) * v for z, v in zip(row, t)] for row in cycle.tolist()], p
                )
                * cycle.transpose()
            ).det()
        )

    def get(T):
        R = T.copy()
        c = U(R)
        for h in [0, 1]:
            R[arm[h]] = 1
            c -= U(R)
            R[arm[h]] = 0
        R[arm[0]] = 1
        R[arm[1]] = 1
        return (c + U(R)) % p

    ext = [0 if j in arm else j * j + 7 for j in range(12)]
    a = get(ext)

    def poly(T):
        vals = [0] * 25
        for w, mats in trials:
            M, N, L = [mats[j] for j in arm]
            initial = sum((t * v for t, v in zip(T, mats)), 0 * M)
            slope = M + 3 * N + 7 * L
            for z in range(25):
                vals[z] += w * int(initial.det())
                initial = initial + slope
        V = (grid * nmod_mat([[z % p] for z in vals], p)).tolist()
        h = max(k for k, x in enumerate(V) if int(x[0]))
        return [h + n - 5, int(V[h][0])]

    for j in range(12):
        if j in arm:
            continue
        y = ext.copy()
        y[j] += 1
        delta = get(y) - a
        if delta == 0:
            continue
        y[j] = (ext[j] - a * pow(delta, -1, p)) % p
        if y[j] and U(y) != 0:
            break
    else:
        raise AssertionError
    assert get(y) == 0
    exponent, witness = poly(y)
    assert (exponent > 0) or not n
    return [j, y[j], U(y), exponent, witness]


def test(i):
    E = ROWS[i]["edges"]
    degree = [sum(k in e for e in E) for k in range(12)]
    assert all(x == 2 for x in degree[8:])
    paths = []
    for j, (a, b) in enumerate(E):
        if a >= 8:
            continue
        prev = [j]
        v = b
        while v >= 8:
            e = next(k for k in range(16) if k != prev[-1] and v in E[k])
            prev.append(e)
            v = sum(E[e]) - v
        if a < v:
            paths.append((a, v, prev))
    assert sum(len(l) for a, b, l in paths) == 16
    assert all(len(l) <= 3 for a, b, l in paths)
    MM = linear(i)
    half = (p + 1) // 2
    options = [
        (u, w * pow(18, -1, p) % p)
        for u, w in (((1 + r) * half % p, 5), (half, 8), ((1 - r) * half % p, 5))
    ]
    assert all(
        sum(pow(u, k, p) * w for u, w in options) % p == pow(k + 1, -1, p)
        for k in range(6)
    )
    trials = []
    for shares in product(options, repeat=4):
        k = 0
        mats = []
        w = 1
        for a, b, l in paths:
            if len(l) == 3:
                (u, v), (u2, v2) = shares[k : k + 2]
                w = w * v * v2 * (1 - u) % p
                k += 2
                tail = MM[l[2]] + u2 * (MM[l[1]] - MM[l[2]])
                mats.append(tail + u * (MM[l[0]] - tail))
            elif len(l) == 2:
                u, v = shares[k]
                w *= v
                k += 1
                mats.append(MM[l[1]] + u * (MM[l[0]] - MM[l[1]]))
            else:
                mats.append(MM[l[0]])
        trials.append((w, mats))
    assert sum(w for w, m in trials) % p == pow(
        2, -sum(len(L) == 3 for _, _, L in paths), p
    )
    checks = []
    for center in range(8):
        arm = [j for j, (a, b, l) in enumerate(paths) if center in [a, b]]
        n = sum(len(paths[j][-1]) - 1 for j in arm)
        vals = [0] * 25
        for w, mats in trials:
            A, B, C = [mats[j] for j in arm]
            initial = 3 * A - 4 * B - 12 * C
            slope = (
                B
                + 3 * C
                + sum(
                    ((j * j + 7) * v for j, v in enumerate(mats) if j not in arm), 0 * A
                )
            )
            for z in range(25):
                vals[z] += w * int(initial.det())
                initial = initial + slope
        V = (grid * nmod_mat([[z % p] for z in vals], p)).tolist()
        order = next((j for j, x in enumerate(V) if int(x[0])), 99)
        assert order < 25
        pole = 19 + n - order
        assert (pole > 0) == (n > 0)
        checks.append(
            [
                n,
                order,
                pole,
                int(V[order][0]),
                radial(i, paths, arm, trials, n) if n else [],
            ]
        )
    return checks


def main():
    indices = sorted(gaps()[0] - set(build()["routes"]) - set(scalar.catalog()))
    assert len(indices) == 63
    census = Counter()
    poles = Counter()
    exterior = Counter()
    cases = []
    for i in indices:
        row = ROWS[i]
        centers = suppress(row)[1]
        choices = list(reductions(row))
        size = max(len(c) for c, _ in choices)
        census[row["core"], len(centers), size] += 1
        if size == 2:
            assert i in (312, 313, 314)
            for c, E in choices:
                if len(c) == 2:
                    assert c == (0, 7) and nx.is_isomorphic(
                        nx.Graph(E), nx.octahedral_graph()
                    )
        checks = test(i)
        assert centers == [j for j, v in enumerate(checks) if not v[0]]
        poles.update(pole for n, order, pole, v, _ in checks if n)
        exterior.update(w[3] for n, _, _, _, w in checks if n)
        cases.append(dict(index=i, centers=centers, stars=checks))
    assert sum(poles.values()) == 400
    print(
        json.dumps(
            dict(
                prime=p,
                cases=cases,
                census=[[*k, v] for k, v in sorted(census.items())],
                poles=dict(sorted(poles.items())),
                exterior=dict(sorted(exterior.items())),
            ),
            indent=1,
        )
    )


if __name__ == "__main__":
    main()
