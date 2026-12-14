"""Seven integrations on each triangle-free six-loop core."""

from itertools import combinations, product
import json
from math import prod
from pathlib import Path
import sympy as sp

from four_lengths import cotrees
from seven5 import transport

here = Path(__file__).resolve().parent
z = sp.Symbol("z")
R = sp.Rational


def pair(U, V, r, s, t):
    A = t * (r + s) + U * (r + t)
    B = s * (r + t) + V * (r + s)
    return [t / A, r / A, s / B, r / B, r * (U * V - s * t) / (A * B)], r / (A * B)


def response(E, T, terminals):
    ix = sorted(set(sum((E[i] for i in T), [])) - set(terminals))
    L = sp.zeros(10)
    for i, t in T.items():
        a, b = E[i]
        v = sp.eye(10)[a, :] - sp.eye(10)[b, :]
        L += v.T * v / t
    X = L.extract(terminals, ix)
    H = L.extract(ix, ix)
    W = L.extract(terminals, terminals) - X * H.inv() * X.T
    return W, sp.factor(prod(T.values()) * H.det())


def shape(W):
    inv = W[:3, :3].inv(method="DM")
    return sp.factor((inv[0, 2] - inv[1, 2]) / (inv[0, 1] - inv[1, 2]))


def verify(core, E, T, terminals, shape0, V0):
    W, V = response(E, T, terminals)
    assert V == V0 and shape(W) == shape0
    pair = json.loads((here / "adjacent.json").read_text())["cores"][str(core)]["pair"]
    arms = [0, 1, 2, *pair]
    assert sorted(set(T) | set(arms)) == list(range(15))
    assert terminals == [E[j][0] for j in pair] + [8, 9]
    cuts = [[j for j in range(15) if bits >> j & 1] for bits, _ in cotrees(E)]
    # Basis 1 and 2 on every affine coordinate.
    for tt in product((1, 2), repeat=5):
        t = T | dict(zip(arms, tt))
        U = sum(prod(t[j] for j in c) for c in cuts)
        L = sp.zeros(10)
        for j in arms:
            a, b = E[j]
            v = sp.eye(10)[a, :] - sp.eye(10)[b, :]
            L += v.T * v / t[j]
        for i, j in product(range(4), repeat=2):
            L[terminals[i], terminals[j]] += W[i, j]
        ix = [0, 7, *terminals[:3]]
        assert U == V * prod(tt) * L.extract(ix, ix).det()
    return dict(
        cotrees=len(cuts), tests=32, terminals=terminals, V=str(V), shape=str(shape0)
    )


def square(core, E, centers):
    tags = [j for j, e in enumerate(E) if not set(e) & {0, 7}]
    ext = [j for j in tags if not set(E[j]) & set(centers)]
    terminals = [a for a, b in E if b == 7 and a] + [8, 9]
    stars = []
    G = sp.S.Zero
    reduced = [*E]
    T = {j: R(j + 1) for j in tags}
    rest = {j: T[j] for j in ext}
    delta = []
    for c in centers:
        edges = [j for j in tags if c in E[j]]
        assert len(edges) == 3
        vertices = [sum(E[j]) - c for j in edges]
        stars.append(vertices)
        delta.append(
            [T[j] / sum(T[i] * T[k] for i, k in combinations(edges, 2)) for j in edges]
        )
    common = sorted(set(stars[0]) & set(stars[1]))
    assert len(common) == 2
    for vertices, g in zip(stars, delta):
        for i, t in enumerate(g):
            pair = sorted(a for j, a in enumerate(vertices) if i != j)
            if pair == common:
                G += t
            else:
                rest[len(reduced)] = 1 / t
                reduced.append(pair)
    rest[len(reduced)] = 1 / G
    reduced.append(common)
    p, q = sp.symbols("p q")
    W, constant = response(reduced, rest | {ext[0]: p, ext[1]: q}, terminals)
    L = shape(W)
    point = {p: ext[0] + 1, q: ext[1] + 1}
    assert L.diff(q).subs(point) != 0
    assert all(sp.degree(a, p) <= 1 and sp.degree(a, q) <= 1 for a in sp.fraction(L))
    powers = []
    for X in delta:
        d = sum(X[i] * X[j] for i, j in combinations(range(3), 2))
        powers.append(d)
    receipt = verify(
        core,
        E,
        T,
        terminals,
        L.subs(point),
        constant.subs(point)
        / (prod(v for j, v in rest.items() if j >= 15) * prod(powers)),
    )
    receipt.update(centers=centers, common=common, untouched=ext, locus=str(L))
    return receipt


def paired():
    # Data in the auxiliary terminal order on core 65.
    a, D, p, q, e, u, v, h, i = sp.symbols("a D p q e u v h i")
    b = D / a
    c = b * (a - p) / (p - b)
    d = a * (b - q) / (q - a)
    f = v * (e - u) / (e - v)
    g = u * (e - v) / (e - u)
    L = (h * i - (a + f) * (b + g)) / ((c + e) * (d + u * v / e) - (a + f) * (b + g))
    A, V1 = pair(c, d, z, a, b)
    B, V2 = pair(h - z, i - D / z, e, f, g)
    W = V1 * V2
    data = [a, D, p, q, e, u, v, h, i, z]
    values = [3, 6, R(7, 3), R(21, 8), 7, 2, 4, 10, 5, 4]
    point = dict(zip(data, map(sp.sympify, values)))

    def ev(x):
        return sp.cancel(x.subs(point))

    assert ev(c * d - D) > 0 and ev((h - z) * (i - D / z) - u * v) > 0
    assert all(ev(t) > 0 for t in A + B)
    jac = sp.Matrix(A + B).jacobian(data).subs(point).det()
    target = (
        W**3
        / (z * e)
        * b
        * (a - b) ** 2
        / ((p - b) ** 2 * (q - a) ** 2)
        * (e**2 - u * v)
        / ((e - u) * (e - v))
    )
    assert abs(jac) == abs(ev(target))
    Le = ev(L.diff(e))
    assert Le != 0 and ev(L) not in [0, 1]
    assert (
        sp.cancel((g * (e + f) / (e + g)) - u)
        == sp.cancel(f * (e + g) / (e + f) - v)
        == 0
    )
    assert (
        sp.cancel(b * (a + c) / (b + c) - p)
        == sp.cancel(a * (b + d) / (a + d) - q)
        == 0
    )
    X = sp.prod([z + p, z + q, h + u - z, z - D / (i + v)])
    # Verify the fixed quartic factor, allowing an arbitrary constant in z.
    assert not sp.factor(W * X / z**2).has(z)
    assert not sp.factor(W * X / z**2).is_zero
    numerator, denominator = sp.fraction(
        sp.cancel(L.subs({k: w for k, w in point.items() if k != e}))
    )
    assert max(sp.degree(t, e) for t in (numerator, denominator)) <= 4
    roots = [-p, -q, h + u, D / (i + v)]
    for t in A + B:
        pol = sp.Poly(
            sp.denom(sp.cancel(t.subs({k: w for k, w in point.items() if k != z}))), z
        )
        assert sp.rem(X.subs(point | {z: z}), pol.as_expr(), z) == 0
    return (
        list(map(ev, A + B)),
        ev(W),
        ev(L),
        dict(
            test_parameters=list(map(str, point.values())),
            quartic_roots=[str(ev(r)) for r in roots],
            shape=str(ev(L)),
            shape_derivative=str(Le),
            jacobian=str(abs(jac / Le)),
            shape_degree=max(int(sp.degree(t, e)) for t in (numerator, denominator)),
        ),
    )


def hermite():
    # Check rational reduction before division by sqrt(P) at both example fibers.
    tests = []
    for P, roots in [
        ((z + 3) * (7 - z), [-3, 7]),
        ((z + 2) * (z + 4) * (7 - z) * (z - 1), [-2, -4, 7, 1]),
    ]:
        degree = len(roots)
        powers = list(range(0 if degree == 2 else -1, degree - 1))
        primitive = [1 / (z - r) ** j for r in roots for j in range(1, 8)]
        if degree == 4:
            primitive += [z ** (-j) for j in range(1, 10)]
        primitive += [z**j for j in range(12)]
        columns = [P * t.diff(z) + P.diff(z) * t / 2 for t in primitive] + [
            z**j for j in powers
        ]
        # The pole-elimination factors are products of units at prime 1009.
        n = len(columns)
        from flint import nmod_mat

        matrix = []
        for w in range(12, 12 + n):
            row = []
            for c in columns:
                a, b = c.subs(z, w).as_numer_denom()
                row.append(int(a) * pow(int(b), -1, 1009) % 1009)
            matrix.append(row)
        rank = nmod_mat(matrix, 1009).rank()
        assert rank == n
        tests.append(dict(basis=powers, rank=rank))
    return tests


def main():
    graphs = json.loads((here.parent / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    records = {}
    for core, centers in ((49, [2, 3]), (52, [1, 3]), (53, [1, 3]), (54, [6, 4])):
        records[core] = square(core, graphs[core]["edges"], centers)
    values, V, L, info = paired()
    for core, order, terminals in [
        (57, [7, 10, 4, 5, 3, 6, 14, 9, 13, 12], [2, 3, 8, 9]),
        (65, [11, 12, 5, 4, 3, 9, 10, 8, 7, 6], [5, 6, 8, 9]),
    ]:
        T = dict(zip(order, values))
        records[core] = verify(
            core, graphs[core]["edges"], T, terminals, L if core == 57 else 1 - 1 / L, V
        )
        records[core]["order"] = order
    print(
        json.dumps(
            dict(cores=records, paired=info, hermite=hermite(), transports=transport()),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
