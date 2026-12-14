"""Independent modular check of the elementary six-point signed-tail numerators."""

from fractions import Fraction
from itertools import permutations, combinations, product
from pathlib import Path
from math import prod
from flint import nmod_mat, fmpz
import json

P = 100000213
assert fmpz(P).is_prime()


def reduce(x):
    u = Fraction(x)
    return u.numerator * pow(u.denominator, -1, P) % P


def gauss():
    q = 220681
    assert q * q % P == 30
    out = []
    for i, root in zip((-1, 1), (30143072, 7559121)):
        assert (35 * root * root - 15 - i * 2 * q) % P == 0
        for j in (root, -root):
            out.append(((1 + j) * pow(2, -1, P) % P, (18 - i * q) * pow(72, -1, P) % P))
    for k in range(8):
        assert sum(w * x**k for x, w in out) % P == pow(k + 1, -1, P)
    return list(product(out, repeat=3))


def matrix(x):
    return nmod_mat(x, P)


def sign(xs):
    return (-1) ** sum(i > j for i, j in combinations(xs, 2))


def subgraph(row):
    E = [tuple(map(int, e)) for e in row["edges"]]
    # Every triangular cycle except the boundary is a face.
    graph = set(E) | {(0, 1), (0, 2), (1, 2)}
    faces = set(
        t
        for t in combinations(range(8), 3)
        if t != (0, 1, 2) and set(combinations(t, 2)) <= graph
    )
    assert len(faces) == 11
    ring = {}
    frontier = [(0, 1)]
    while frontier:
        a, b = frontier.pop()
        matches = [f for f in faces if a in f and b in f]
        if not matches:
            continue
        assert len(matches) == 1
        f = matches[0]
        faces.remove(f)
        c = sum(f) - a - b
        frontier.extend([(a, c), (c, b)])
        if 3 in f:
            d = (a, b, c)
            k = d.index(3)
            ring[d[(k + 1) % 3]] = d[(k + 2) % 3]
    assert not faces
    chain = [min(ring)]
    while ring[chain[-1]] != chain[0]:
        chain.append(ring[chain[-1]])
    assert len(chain) == len(ring)
    return E, chain


def evaluate(E, chain, weights):
    J = range(5)
    R = range(4)

    def lap(t):
        L = [[0] * 5 for _ in J]
        for (i, j), v in zip(E, t):
            L[j - 3][j - 3] += v
            if i >= 3:
                L[i - 3][i - 3] += v
                L[j - 3][i - 3] -= v
                L[i - 3][j - 3] -= v
        return matrix(L)

    w = dict(zip(E, weights))
    L = lap(weights)
    U = int(L.det())
    assert U
    G = L.inv()
    sigma = int(G[0, 0])
    source = matrix([[w.get((k, i + 3), 0) for k in (1, 2)] for i in J])
    Y = [(0, 0), (1, 0), (0, 1)] + [tuple(map(int, x)) for x in (G * source).tolist()]
    # Use the complementary columns of a reversed-order kernel.
    H = matrix(
        [
            [Y[x + y - i][u] - Y[i][u] if i in (x, y) else 0 for x, y in E]
            for u in (0, 1)
            for i in range(3, 8)
        ]
    )
    Hrev = matrix([list(reversed(v)) for v in H.tolist()])
    Z, n = Hrev.nullspace()
    if n != 5:
        return 0
    Z = matrix([[v for v in r[:n]] for r in reversed(Z.tolist())])
    assert H * Z == nmod_mat(10, 5, P)
    sig = matrix([weights] + Z.transpose().tolist()[1:] + H.tolist())
    if not sig.det():
        raise ValueError("degenerate Gram")
    factor = int((H * H.transpose()).det()) * pow(int(sig.det()), -1, P) % P
    T = [list(map(int, r)) for r in Z.transpose().tolist()[1:]]
    d = [lap(v) for v in T]
    A = [m * G for m in d]
    z = [[-int(x[i + 1, 0]) * pow(2, -1, P) % P for x in A] for i in R]
    a = 0
    da = [0] * 4
    for i, j in combinations(chain, 2):
        e = E.index(tuple(sorted((i, 3))))
        f = E.index(tuple(sorted((j, 3))))
        b = (Y[i][0] - Y[3][0]) * (Y[j][1] - Y[3][1]) - (Y[j][0] - Y[3][0]) * (
            Y[i][1] - Y[3][1]
        )
        a += weights[e] * weights[f] * b
        for k in R:
            da[k] += b * (T[k][e] * weights[f] + T[k][f] * weights[e])
    V = [
        [
            (int(L[i + 1, 0]) * da[k] - 2 * a * int(d[k][i + 1, 0])) * pow(4, -1, P) % P
            for k in R
        ]
        for i in R
    ]
    C = {}
    for i, j in combinations(R, 2):
        h = (A[i] * d[j] - A[j] * d[i]) * pow(4, -1, P)
        C[i, j] = h
    # Full Laplacian expansion of the exterior Pfaffian.
    ans = 72 * a * int(matrix(z).det())
    for i in R:
        B = z.copy()
        B[i] = V[i]
        ans += 48 * sigma * int(matrix(B).det())
    for i, j in combinations(R, 2):
        k, l = [x for x in R if x != i and x != j]
        for x, y in combinations(R, 2):
            u, v = [r for r in R if r != x and r != y]
            s = sign((i, j, k, l)) * sign((x, y, u, v)) * int(C[i, j][x + 1, y + 1])
            if x < u:
                ans += 24 * a * sigma**2 * s * int(C[k, l][u + 1, v + 1])
            ans += 72 * a * sigma * s * (z[u][k] * z[v][l] - z[u][l] * z[v][k])
            ans += (
                16
                * sigma**2
                * s
                * (
                    V[u][k] * z[v][l]
                    - V[u][l] * z[v][k]
                    + z[u][k] * V[v][l]
                    - z[u][l] * V[v][k]
                )
            )
    return ans * factor * U**8 % P


def interpolate(vals, x):
    # Interpolate at first ten positive integers.
    return (
        sum(
            v * prod((x - j) * pow(i - j, -1, P) % P for j in range(1, 11) if i != j)
            for i, v in enumerate(vals[:10], 1)
        )
        % P
    )


def divisor(E, t, kind):
    n = 3 + (kind == "D")
    R = range(n, 8)
    w = dict(zip(E, t))
    return int(
        matrix(
            [
                [
                    (
                        sum(v for e, v in w.items() if i in e)
                        if i == j
                        else -w.get(tuple(sorted((i, j))), 0)
                    )
                    for j in R
                ]
                for i in R
            ]
        ).det()
    )


def check(base):
    poles = json.loads((base / "active_poles.json").read_text())["orbits"]
    avg = json.loads((base / "active_bundles.json").read_text())["classes"]
    ga = gauss()
    report = []
    for row in poles:
        E, chain = subgraph(row)
        base_length = [1 + (7 * i + 3 * i * i) % 17 for i in range(15)]
        assert evaluate(E, chain, base_length) == reduce(row["value"])
        for a in row["poles"]:
            pos, x, y = a["first"]
            vals = []
            for k in range(1, 12):
                t = base_length.copy()
                t[pos] = k
                vals.append(evaluate(E, chain, t))
            assert interpolate(vals, 11) == vals[-1]
            assert interpolate(vals, reduce(x)) == reduce(y)
            t[pos] = reduce(x)
            assert not divisor(E, t, a["divisor"]) and reduce(y)
        item = next(d for d in avg if row["disks"][0] in d["roots"])
        ix = item["roots"].index(row["disks"][0])
        for p in permutations(range(1, 5)):
            labels = [5, 5, 5, 0, *p]
            edges = ["".join(map(str, sorted((labels[i], labels[j])))) for i, j in E]
            if sorted(set(edges)) == item["graph"]:
                break
        else:
            raise AssertionError
        axes = [[j for j, b in enumerate(edges) if b == a] for a in item["graph"]]
        assert len(axes[0]) == 1
        values = [1 + (13 * k + 5 * k * k) % 37 for k in range(12)]
        geo = prod(v for a, v in zip(axes, values) if len(a) == 2)
        sums = [0] * 11
        for data in ga:
            w = prod(y for x, y in data) % P
            z = iter(x for x, y in data)
            t = [0] * 15
            for a, v in zip(axes, values):
                if len(a) == 1:
                    t[a[0]] = v
                else:
                    i, j = a
                    x = next(z)
                    t[i] = v * x % P
                    t[j] = v * (1 - x) % P
            for m in range(11):
                t[axes[0][0]] = m + 1
                sums[m] += w * evaluate(E, chain, t)
        vals = [x * geo * row["orientation"] * 24 * len(row["disks"]) % P for x in sums]
        assert interpolate(vals, 11) == vals[-1]
        tests = [interpolate(vals, reduce(item0["first"])) for item0 in item["tests"]]
        assert tests == [reduce(u["numerators"][ix]) for u in item["tests"]]
        for item0 in item["tests"][1:]:
            t[axes[0][0]] = reduce(item0["first"])
            assert not divisor(E, t, item0["test"])
        report.append([row["disks"][0], tests])
    return report


if __name__ == "__main__":
    base = (
        Path(__file__).resolve().parents[2]
        / "explore"
        / "five-d-cs-costello"
        / "order-six"
        / "planar"
        / "triangle"
    )
    print(json.dumps(check(base), indent=2))
