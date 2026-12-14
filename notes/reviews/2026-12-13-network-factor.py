"""Original signed Jacobians and direct rational quadrature on network slices."""

from itertools import combinations
from math import factorial, prod
from random import Random
import json

from flint import fmpq as Q, fmpq_mat as Mat


def series(a, b):
    return ("S", a, b)


def parallel(a, b):
    return ("P", a, b)


def chain(length):
    if length == 1:
        return ()
    return series((), chain(length - 1))


def degree(t):
    if not t:
        return 1
    op, a, b = t
    d = degree(a) + degree(b) - 3 * (op == "P")
    assert 1 <= d <= 3
    return d


def code(t):
    return "." if not t else t[0] + code(t[1]) + code(t[2])


def shape(t):
    if not t:
        return 0
    return int(t[0] == "P") + shape(t[1]) + shape(t[2])


def beta(a, b):
    return Q(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))


def chart(t, det, seed):
    L = degree(t)
    r = shape(t)
    j = {1: 0, 2: 4, 3: 7}[L]
    K = list(combinations(range(5), 2))
    edge = K[j]
    lengths = [1, 1, 1, 1, 2, 2, 2, 3, 3, 3]
    rng = Random(2713 + seed)
    basis = [(1, 1), (1, det + 1)]
    sources = {
        v: [
            int(v == edge[0]) - int(v == edge[1]),
            rng.randrange(-7, 9),
            rng.randrange(-7, 9),
        ]
        for v in range(5)
    }
    extra = {}
    outside = []
    end = 5
    for k, (u, v) in enumerate(K):
        if k == j:
            continue
        for _ in range(lengths[k] - 1):
            outside.append((u, end))
            sources[end] = [0, rng.randrange(-7, 9), rng.randrange(-7, 9)]
            u = end
            end += 1
        outside.append((u, v))
    # Balance at old vertex 4, omitted from the grounded solve.
    edges = outside.copy()
    ops = []
    marks = []
    splits = []
    exponents = []

    def build(tree, i, j, indices, route):
        nonlocal end
        if not tree:
            edges.append((i, j))
            m = (len(marks) + seed) % 3
            marks.append(m)
            splits.append(route)
            return m
        op, a, b = tree
        k = len(ops)
        ops.append(op)
        exponents.append(None)
        if op == "S":
            vertex = end
            end += 1
            extra[vertex] = [0, *basis[indices[degree(a) - 1]]]
            left, right = indices[: degree(a) - 1], indices[degree(a) :]
            u, v = vertex, vertex
        else:
            free = [i for i in (0, 1) if i not in indices]
            n = degree(a) - 1 - len(indices)
            left, right = indices + free[:n], indices + free[n:]
            u, v = j, i
        assert len(left) == degree(a) - 1 and len(right) == degree(b) - 1
        m = build(a, i, u, left, route + [(k, 0)])
        n = build(b, v, j, right, route + [(k, 1)])
        exponents[k] = (
            (degree(a) - 1, degree(b) - 1)
            if op == "S"
            else (3 - degree(a) + shape(a) + m, 3 - degree(b) + shape(b) + n)
        )
        return m + n

    m = build(t, *edge, list(range(L - 1)), [])
    assert len(edges) == 19 + 3 * r and len(extra) == L - 1 + 2 * r
    vertices = [v for v in range(end) if v != 4]
    B = Mat([[int(v == a) - int(v == b) for v in vertices] for a, b in edges])
    tree = []
    chords = []
    for i in range(len(edges)):
        if Mat([B.tolist()[h] for h in tree + [i]]).rank() > len(tree):
            tree.append(i)
        else:
            chords.append(i)
    assert len(chords) == 6 + r
    old = Mat([sources.get(v, [0] * 3) for v in vertices])
    factors = [rng.randrange(1, 8) for _ in extra]
    divided = {v: [f * x for x in extra[v]] for v, f in zip(extra, factors)}
    local = [vertices.index(v) for v in extra]
    exterior = [Q(i + seed + 3, i + seed + 2) for i in range(len(outside))]
    keep = [v for v in vertices if v in sources]
    C = Mat([[int(w == a) - int(w == b) for w in keep] for a, b in outside])
    W = Mat([[x / s for x in row] for row, s in zip(C.tolist(), exterior)])
    p = Mat([[int(v == edge[0]) - int(v == edge[1]) for v in keep]])
    R = (p * (C.transpose() * W).inv() * p.transpose())[0, 0]

    def evaluate(T, word):
        z = T[0]
        times = exterior.copy()
        D = Mat(len(edges), len(edges) - 1)
        for i in range(1, len(outside)):
            D[i, i - 1] = 1
        for e, path in enumerate(splits, len(outside)):
            X = R * (1 - z) / z
            D[e, len(outside) - 1] = -1 / (z * (1 - z))
            for k, side in path:
                x = T[1 + k]
                v = x if not side else 1 - x
                sign = 1 if ops[k] == "S" else -1
                D[e, len(outside) + k] = sign * (-1 if side else 1) / v
                X *= v**sign
            times.append(X)
        weighted = Mat([[x / s for x in row] for row, s in zip(B.tolist(), times)])
        Y = weighted * (B.transpose() * weighted).inv()
        P = Y * B.transpose()
        A = Y * old
        U = Mat([[(P[i, e] - int(i == e)) for e in range(len(edges))] for i in chords])
        deriv = Mat(
            [
                [U[k, e] * A[e, j] for e in range(len(edges))]
                for k in range(len(chords))
                for j in range(3)
            ]
        )
        test = deriv * D
        active = [len(outside) + i for i, op in enumerate(ops) if op == "S"]
        fixed = test.tolist()
        blocks = []
        for h, c in enumerate(active):
            assert not any(row[c] for row in fixed)
            block = Mat([[Y[e, v] * D[e, c] for v in local] for e in range(len(edges))])
            part = U * block
            assert not any(part[k, i] for k in range(len(chords)) for i in range(h))
            blocks.append(part)
            for k in range(len(chords)):
                for j in range(3):
                    test[3 * k + j, c] = part[k, h] * divided[vertices[local[h]]][j]
        f = test.det() / prod(factors)
        if T == X and len(active) <= 6:
            # Independent finite differences of the multilinear coefficient.
            check = Q(0)
            for d in range(len(active) + 1):
                for chosen in combinations(range(len(active)), d):
                    M = Mat(fixed)
                    for h, c in enumerate(active):
                        for k in range(len(chords)):
                            for j in range(3):
                                M[3 * k + j, c] = sum(
                                    blocks[h][k, i] * extra[vertices[local[i]]][j]
                                    for i in chosen
                                )
                    check += (-1) ** (len(active) - d) * M.det()
            assert check == f
        if word:
            f *= prod(A[e, 0] ** power for e, power in enumerate(marks, len(outside)))
        return f

    X = [Q(2, 5)] + [Q(k + 2, k + 5) for k in range(len(ops))]
    axes = [(3 - L + r + m, 6 + L - 2)] + exponents
    return dict(evaluate=evaluate, axes=axes, X=X, marks=marks, order=ops, m=m)


def quadrature(n):
    x = [Q(j + 1, n + 1) for j in range(n)]
    V = Mat([[v**k for v in x] for k in range(n)])
    w = V.inv() * Mat([[Q(1, k + 1)] for k in range(n)])
    return [(x[i], w[i, 0]) for i in range(n)]


def power(p, x):
    return x ** p[0] * (1 - x) ** p[1]


def integrate(data, marked, trace):
    X = data["X"]
    f = data["evaluate"]
    out = f(X, marked)
    assert out
    init = out
    count = 1
    axes = data["axes"][:]
    if not marked:
        assert all(z == "S" for z in data["order"])
        axes[0] = (axes[0][0] - data["m"], axes[0][1])
    for k, (a, b) in enumerate(axes):
        line = Q(0)
        for y, w in quadrature(a + b + 2):
            T = X.copy()
            T[k] = y
            fy = f(T, marked)
            count += 1
            assert fy * power((a, b), X[k]) == init * power((a, b), y), (
                k,
                a,
                b,
                y,
                fy / init,
                power((a, b), y) / power((a, b), X[k]),
            )
            line += w * fy
        out *= line / init
        assert line * power((a, b), X[k]) == init * beta(a + 1, b + 1)
    trace.append(count)
    return out


def run(tree, det, seed):
    L = degree(tree)
    r = shape(tree)
    times = []
    old = chart(chain(L), det, seed)
    new = chart(tree, det, seed)
    base = integrate(old, False, times)
    value = integrate(new, True, times)
    ratio = value / base
    expected = Q(factorial(L - 1)) * prod(
        beta(a + 1, b + 1) for a, b in new["axes"][1:]
    )
    expected *= prod(Q(4 - L + i, 9 + i) for i in range(r + new["m"]))
    assert abs(ratio) == expected * abs(det) ** r
    return dict(
        tree=code(tree),
        length=L,
        parallel=r,
        marks=new["marks"],
        seed=seed,
        determinant=det,
        base=str(base),
        child=str(value),
        ratio=str(ratio),
        solves=sum(times),
    )


def census():
    """A parallel node occurs exactly at a carry in the edge counts."""
    from math import comb
    from functools import cache
    from hashlib import sha256
    from pathlib import Path

    @cache
    def integrand(a, b):
        return sum(Q((-1) ** j * comb(b, j), a + 1 + j) for j in range(b + 1))

    @cache
    def shapes(e):
        if e == 1:
            return (0,)
        return tuple(
            (u, v) for a in range(1, e) for u in shapes(a) for v in shapes(e - a)
        )

    def integrate_tree(tree, H):
        def label(t):
            if type(t) is int:
                return 1, t, Q(1)
            i, m, F = label(t[0])
            j, k, G = label(t[1])
            x, a = divmod(i - 1, H)
            y, b = divmod(j - 1, H)
            if x + y == (i + j - 1) // H:
                value = integrand(a, b)
            else:
                value = integrand(H - 1 - a + x + m, H - 1 - b + y + k)
            return i + j, m + k, F * G * value

        E, M, value = label(tree)
        R, L = divmod(E - 1, H)
        return (
            value
            * factorial(L)
            * integrand(H - L - 1 + R + M, 5 + L)
            / integrand(H - L - 1, 5 + L)
        )

    root = Path(__file__).resolve().parents[2]
    directory = (
        root
        / "explore"
        / "circuit-general"
        / "six-loop-three-dimensions"
        / "general"
        / "networks"
    )
    data = json.loads((directory / "factors.json").read_text())
    for item in data["samples"]:
        assert str(integrate_tree(item["expression"], 3)) == item["ratio"]
    count = 0
    for entry in data["census"]:
        E = entry["edges"]
        values = [integrate_tree(t, entry["H"]) for t in shapes(E)]
        assert (
            len(values) == entry["expressions"]
            and len(set(values)) == entry["distinct"]
        )
        assert str(min(values)) == entry["low"] and str(max(values)) == entry["high"]
        assert (
            sha256(" ".join(map(str, values)).encode()).hexdigest() == entry["digest"]
        )
        count += len(values)
    return dict(samples=len(data["samples"]), expressions=count)


if __name__ == "__main__":
    A, B, C = map(chain, (1, 2, 3))
    P = parallel(B, B)
    trees = [
        parallel(A, C),
        parallel(C, A),
        P,
        parallel(B, C),
        parallel(C, B),
        parallel(C, C),
        series(P, P),
        parallel(series(A, P), parallel(C, B)),
        series(parallel(B, series(P, B)), A),
        parallel(series(P, parallel(C, B)), parallel(C, C)),
    ]
    results = []
    for tree in trees:
        tests = [run(tree, det, seed) for det, seed in ((1, 0), (5, 1), (-3, 2))]
        assert Q(tests[0]["ratio"]) * Q(tests[1]["ratio"]) > 0
        assert Q(tests[0]["ratio"]) * Q(tests[2]["ratio"]) * (-1) ** shape(tree) > 0
        results.extend(tests)
    print(json.dumps(dict(census=census(), trials=results), indent=1))
