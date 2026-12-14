"""Coplanar anchors and the leading Pfaffian on the grounded divisor."""

from hashlib import sha256
from itertools import combinations
from math import factorial, prod
import json
from flint import fmpq as Q, fmpq_mat as Mat, nmod_mat
from rooted_support import pieces, P
from support import separator_sets
from tri import diags, chord


def force(edges, vertices, points):
    return [
        [points[i][d] - points[a + b - i][d] if i in (a, b) else 0 for a, b in edges]
        for d in range(3)
        for i in (vertices if d < 2 else vertices[1:] + vertices[:1])
    ]


def ground(edges, vertices, t):
    C = [[(a == i) - (b == i) for a, b in edges] for i in vertices]
    return [[sum(u * v * w for u, v, w in zip(A, B, t)) for B in C] for A in C]


def base():
    Z = [
        [0, 0, 0],
        [1, 0, 0],
        [0, 1, 0],
        [2, 3, 0],
        [-1, -4, 3],
        [-5, -2, 2],
        [2, 3, 1],
    ]
    anchors = (0, 1, 2, 3)
    assert [
        A for A in combinations(range(7), 4) if not Mat([[1] + Z[i] for i in A]).det()
    ] == [anchors]
    assert all(
        Mat([[1] + Z[i] for i in A]).rank() == 3 for A in combinations(range(7), 3)
    )
    edges = [(a, b) for a, b in combinations(range(6), 2) if b >= 3 and b - a != 3]
    S = Mat(force(edges, [3, 4, 5], Z))
    t = S.solve(Mat([[0]] * 8 + [[1]])).entries()
    assert [86 * x for x in t] == [-56, -88, 48, 86, 29, 86, -26, -4, -12]
    L = Mat(ground(edges, [3, 4, 5], t))
    assert S.det() == -1032 and L.det() == Q(1, 43)
    E = edges + list(combinations((0, 1, 2, 6), 2)) + [(3, 6)]
    F = Mat(force(E, list(range(7)), Z))
    A, r = F.transpose().rref()
    assert r == 15
    G = Mat([row[:-1] for row in F.tolist()])
    h = Mat([[row[-1]] for row in F.tolist()])
    weights = (-(G.transpose() * G).solve(G.transpose() * h)).entries() + [Q(1)]
    assert weights[:9] == t
    assert (F * Mat([weights]).transpose()).rank() == 0
    stress = Mat(ground(E, list(range(7)), weights))
    assert stress.rank() == 3 and stress[6, 6] == 0
    assert [
        J
        for J in combinations(range(7), 3)
        if Mat([stress.tolist()[i] for i in J]).rank() < 3
    ] == [(4, 5, 6)]
    return [str(x) for x in weights]


def scalar(k):
    v = sum(
        Q(
            (-2) ** j * factorial(j + 1) * factorial(2 * k),
            factorial(2 * j) * 2 ** (k - j) * factorial(k - j),
        )
        for j in range(k + 1)
    )
    assert v == Q(3 * prod(range(1, 2 * k, 2)), (2 * k - 1) * (2 * k - 3))
    return v * Q(6 * (-1) ** k, 2 ** (2 * k - 2))


def test(b, i, T, root, trial):
    v = [root] + [j for j in range(3, b + 3) if j != root]
    edges = diags(T)
    t = [
        1
        + int.from_bytes(sha256(f"{i},{root},{trial},{k}".encode()).digest()[:4], "big")
        % (P - 1)
        for k in range(3 * b)
    ]
    pick = next(k for k, e in enumerate(edges) if min(e) >= 3 and root in e)

    def minor(x):
        t[pick] = x
        L = ground(edges, v, t)
        return int(nmod_mat([r[1:] for r in L[1:]], P).det())

    a = minor(0)
    slope = (minor(1) - a) % P
    if not a or not slope:
        return
    assert not minor(-a * pow(slope, -1, P) % P)
    L = nmod_mat(ground(edges, v, t), P)
    if not L.det():
        return
    w = dict(zip(edges, t))
    B = nmod_mat([[w.get((c, j), 0) for c in (1, 2)] + [int(j == root)] for j in v], P)
    X = L.solve(B).tolist()
    assert not X[0][2]
    points = [[0, 0, 0], [1, 0, 0], [0, 1, 0]] + [None] * b
    for j, row in zip(v, X):
        points[j] = list(map(int, row))
    S = nmod_mat(force(edges, v, points), P)
    assert (S * nmod_mat([[x] for x in t], P)).entries() == [0] * (3 * b - 1) + [1]
    succ = {
        u[(u.index(root) + 1) % 3]: u[(u.index(root) + 2) % 3] for u in T if root in u
    }
    order = [min(succ)]
    while succ[order[-1]] != order[0]:
        order.append(succ[order[-1]])
    steps = [
        [w[chord((j, root))] * (points[j][d] - points[root][d]) % P for d in (0, 1)]
        for j in order
    ]
    area = sum(x * v - y * u for (x, y), (u, v) in combinations(steps, 2)) % P
    if area and S.det():
        return [i, root, trial, pick, t[pick], int(L.det()), int(S.det()), area]


def count(b):
    out = []
    for i, raw in enumerate(pieces(3, b)):
        T = [tuple(raw[k : k + 3]) for k in range(0, len(raw), 3)]
        if separator_sets(T):
            continue
        for root in range(3, b + 3):
            for trial in range(4):
                z = test(b, i, T, root, trial)
                if z:
                    out.append(z)
                    break
            else:
                raise AssertionError((b, i, root))
    return dict(
        size=b,
        controls=len(out),
        first=out[0],
        last_trial=max(x[2] for x in out),
        digest=sha256(json.dumps(out).encode()).hexdigest(),
    )


def compare():
    from active_poles import orbits, laplacian, eval_poly

    out = []
    for T, members in orbits():
        e = diags(T)
        t = [Q(1 + (7 * i + 3 * i * i) % 17) for i in range(15)]

        def minor(x):
            t[-1] = Q(x)
            return Mat([r[1:] for r in laplacian(e, t).tolist()[1:]]).det()

        a = minor(0)
        assert not minor(-a / (minor(1) - a))
        L = laplacian(e, t)
        w = dict(zip(e, t))
        X = [[0, 0, 0], [1, 0, 0], [0, 1, 0]] + L.solve(
            Mat(
                [
                    [w.get((j, i), 0) for j in (1, 2)] + [int(i == 3)]
                    for i in range(3, 8)
                ]
            )
        ).tolist()
        succ = {u[(u.index(3) + 1) % 3]: u[(u.index(3) + 2) % 3] for u in T if 3 in u}
        j = min(succ)
        x = y = area = 0
        for _ in succ:
            a, b = (w[chord((3, j))] * (X[j][d] - X[3][d]) for d in (0, 1))
            area += x * b - y * a
            x += a
            y += b
            j = succ[j]
        assert not x and not y
        pred = (
            scalar(2) * area * L.det() ** 8 * Mat(force(e, list(range(3, 8)), X)).det()
        )
        assert pred and pred == eval_poly(T, t, False)
        out.append(str(pred))
    return sha256(json.dumps(out).encode()).hexdigest()


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                weights=base(),
                scalars=[str(scalar(k)) for k in range(1, 41)],
                compare=compare(),
                prime=P,
                census=[count(b) for b in range(3, 8)],
            ),
            indent=2,
        )
    )
