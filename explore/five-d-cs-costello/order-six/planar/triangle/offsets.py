"""Offset invariance of the signed linear counts, tested in all single-offset limits."""

from itertools import permutations, product, combinations
from collections import Counter
from hashlib import sha256
from random import Random
from flint import fmpq as F, fmpq_mat as Matrix
import json
from tri import orientation, diags, tri, sign


def area(u, v, w):
    return (v[0] - u[0]) * (w[1] - u[1]) - (v[1] - u[1]) * (w[0] - u[0])


def triangles(h):
    for t in tri(h):
        yield t, diags(t), orientation(t)


def layouts(Y, disks):
    h = len(Y) - 3
    v = range(3, h + 3)
    good = set(
        (i, j, k) for i, j, k in permutations(range(h + 3), 3) if area(Y[i], Y[j], Y[k]) > 0
    )
    assert len(good) * 2 == (h + 3) * (h + 2) * (h + 1)
    per = [((0, 1, 2) + p, sign(p)) for p in permutations(v)]
    for i, (T, E, s) in enumerate(disks):
        for p, b in per:
            if all((p[x], p[y], p[z]) in good for x, y, z in T):
                # keep original edge order, replace interior labels
                edges = [(p[u], p[v]) for u, v in E]
                yield i, p, s * b, edges, [tuple(p[x] for x in f) for f in T]


def matrix_data(Y, E):
    h = len(Y) - 3
    B = []
    for a in range(2):
        for i in range(3, h + 3):
            B.append([(int(i == u) - int(i == v)) * (Y[u][a] - Y[v][a]) for u, v in E])
    H = Matrix(B)
    R, r = H.rref()
    assert r == 2 * h
    pivots = [next(i for i, v in enumerate(row) if v) for row in R.tolist()]
    K = Matrix(
        [
            [int(i == j) - (R[pivots.index(i), j] if i in pivots else 0) for i in range(3 * h)]
            for j in range(3 * h)
            if j not in pivots
        ]
    )
    horizontal = Matrix(K.tolist() + B).det()
    assert horizontal
    K = K.transpose()
    O = Matrix([[int(i == u or i == v) for u, v in E] for i in range(3, h + 3)])
    return K, O * K, (1 if horizontal > 0 else -1)


def factor_sign(Y, E, T, base, uniform, active, weights, q, l):
    # Check the product rule in new local label and edge orders.
    outer = (0, 1, 2)
    active_ids = sorted(i + 3 for i in active)
    links = {tuple(sorted(e)) for e, x in zip(E, base) if x > 0} | {(0, 1), (0, 2), (1, 2)}

    def inside(t, i):
        return all(area(Y[a], Y[b], Y[i]) > 0 for a, b in zip(t, t[1:] + t[:1]))

    faces = []
    for i, j, k in combinations(list(outer) + active_ids, 3):
        if all(e in links for e in [(i, j), (j, k), (i, k)]):
            t = (i, j, k) if area(Y[i], Y[j], Y[k]) > 0 else (i, k, j)
            if not any(inside(t, x) for x in active_ids):
                faces.append(t)
    assert len(faces) == 2 * len(active) + 1
    initial = {tuple(sorted(e)): x for e, x in zip(E, base)}
    slope = {tuple(sorted(e)): x for e, x in zip(E, uniform)}

    def part(corners, labels, triangles, root):
        # Work directly in the original planar positions.
        V = list(corners) + labels
        local = [tuple(V.index(i) for i in t) for t in triangles]
        edges = diags(local)
        K, O, c = matrix_data([Y[i] for i in V], edges)
        d = len(labels)
        assert len(edges) == 3 * d and not d % 2
        vals = initial if root else slope
        currents = Matrix([[vals[tuple(sorted((V[i], V[j])))]] for i, j in edges])
        assert all(z[0] > 0 for z in currents.tolist())
        coeff = []
        for k, i in enumerate(labels):
            v = i - 3
            e = tuple(sorted((k + 3, V.index(q[v] + 3))))
            coeff.append([int(e == f) - weights[v, q[v]] * int(k + 3 in f) for f in edges])
        C = Matrix(coeff)
        assert C * currents == Matrix(
            [[weights[i - 3, q[i - 3]] * int(not root or i - 3 == l)] for i in labels]
        )
        J = (C * K).det()
        assert J
        return c * orientation(local) * (1 if J > 0 else -1)

    result = part(outer, active_ids, faces, True)
    seen = 0
    for t in faces:
        labels = [i for i in range(3, len(Y)) if i not in active_ids and inside(t, i)]
        seen += len(labels)
        if labels:
            vertices = set(t) | set(labels)
            result *= part(t, labels, [f for f in T if set(f) <= vertices], False)
    assert seen + len(active) == len(Y) - 3
    return result


def signed(Y, disks, choices, weights):
    h = len(choices)
    v = list(range(h))
    hashes = sha256()
    count = [Counter() for _ in range(h + 2)]
    signs = [0] * (h + 2)
    for index, p, s, E, T in layouts(Y, disks):
        edges = {tuple(sorted((i - 3, j - 3))): a for a, (i, j) in enumerate(E)}
        if not all((i, j) in edges for i, j in weights if i < j):
            continue
        K, O, c = matrix_data(Y, E)
        for q in product(*choices):
            selected = [edges[tuple(sorted((i, j)))] for i, j in enumerate(q)]
            # divide tight differences by positive thresholds
            B = Matrix(
                [[K[selected[i], k] / weights[i, j] - O[i, k] for k in v] for i, j in enumerate(q)]
            )
            det = B.det()
            if not det:
                continue
            A = B.inv()
            U = K * A
            R = O * A
            w = s * c * (1 if det > 0 else -1)
            cuts = U.tolist() + [
                [U[edges[tuple(sorted((i, j)))], k] / t - R[i, k] - int(i == k) for k in v]
                for (i, j), t in weights.items()
                if q[i] != j
            ]
            uniform = [sum(row) for row in cuts]
            for l in range(h + 2):
                base = [
                    (
                        sum(row)
                        if l == h
                        else sum((k + 2) * z for k, z in enumerate(row)) if l == h + 1 else row[l]
                    )
                    for row in cuts
                ]
                if any((a, b) < (0, 0) for a, b in zip(base, uniform)):
                    continue
                assert all((a, b) > (0, 0) for a, b in zip(base, uniform))
                positive = {e for e, x in zip(E, base) if x > 0}
                active = {a - 3 for e in positive for a in e if a >= 3}
                assert len(positive) == 3 * len(active)
                assert all((i in active) == (j in active) for i, j in weights)
                if l < h:
                    assert l in active
                else:
                    assert len(active) == h
                # active-only positivity reconstructs a triangulation with no extra vertices
                t = set(positive) | {(0, 1), (0, 2), (1, 2)}
                assert all(i < 3 or i - 3 in active for e in t for i in e)
                if len(active) < h:
                    assert w == factor_sign(Y, E, T, base, uniform, active, weights, q, l)
                count[l][str(len(active))] += 1
                signs[l] += w
                hashes.update(f"{index} {p} {q} {l} {w} {sorted(active)}\n".encode())
    assert len(set(signs)) == 1
    return dict(
        signed=signs[0], roots=[dict(sorted(u.items())) for u in count], sha256=hashes.hexdigest()
    )


def trial(h, graph, seed, disks):
    rng = Random(seed)
    Y = [(F(0), F(0)), (F(1), F(0)), (F(0), F(1))]
    for _ in range(h):
        a, b, c = rng.sample(range(11, 500), 3)
        Y.append((F(a, a + b + c), F(b, a + b + c)))
    choices = [[] for _ in range(h)]
    weights = {}
    for e in graph:
        for i, j in (e, e[::-1]):
            choices[i].append(j)
            weights[i, j] = F(rng.randint(1, 800), 30000)
    return dict(h=h, graph=graph, seed=seed, **signed(Y, disks, choices, weights))


def run():
    rows = []
    for h in (2, 4, 6):
        disks = list(triangles(h))
        for r in ((1,) if h < 6 else (5, 7)):
            rows.append(trial(h, [(j, j + 1) for j in range(0, h, 2)], r, disks))
        if h > 2:
            rows.append(trial(h, [(0, j) for j in range(1, h)], 1, disks))
    return rows


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
