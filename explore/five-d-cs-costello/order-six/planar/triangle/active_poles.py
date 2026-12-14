"""The active five-vertex numerator on the two determinant divisors."""

import json
from itertools import combinations, permutations
from hashlib import sha256
from flint import fmpq as Q, fmpq_mat as Mat
from tri import diags, sign, tri, key, chord, orientation
from support import separator_sets
from tail_pfaffian import chart, finite
from split_tail import coordinates

I = range(5)
J = range(4)
E = range(15)


def orbits():
    tables = {}
    for index, T in enumerate(tri(5)):
        if separator_sets(T):
            continue
        for root in range(3, 8):
            S = sorted(set(range(3, 8)) - {root})
            family = set()
            for p in permutations(range(3)):
                for q in permutations(range(4, 8)):
                    f = {**dict(enumerate(p)), root: 3, **dict(zip(S, q))}
                    family.add(key(tuple(tuple(map(f.get, t[:: sign(p)])) for t in T)))
            rep = min(family)
            if rep not in tables:
                tables[rep] = (index, root, family, [])
            i, r, known, members = tables[rep]
            assert known == family
            members.append([index, root])
    assert len(tables) == 12
    assert sum(len(z[-1]) for z in tables.values()) == 60
    for T, (i, r, family, members) in tables.items():
        assert len(family) == 24 * len(members)
        for p in permutations(range(3)):
            for q in permutations(range(4, 8)):
                f = {**dict(enumerate(p)), 3: 3, **dict(zip(range(4, 8), q))}
                S = key(tuple(tuple(map(f.get, t[:: sign(p)])) for t in T))
                assert S in family
                e = [diags(S).index(chord(tuple(map(f.get, x)))) for x in diags(T)]
                assert orientation(T) == orientation(S) * sign(e) * sign(p) * sign(q)
        yield T, members


def laplacian(edges, t):
    w = dict(zip(edges, t, strict=True))

    def entry(i, j):
        if i == j:
            return sum(v for e, v in w.items() if i in e)
        return -w.get(chord((i, j)), 0)

    return Mat([[entry(i + 3, j + 3) for j in I] for i in I])


def coordinates_on_kernel(F, t):
    # Wedge the four-form before F and take the radial vector first.
    a, r = F.rref()
    if r != 10:
        return None, None
    pivots = [next(j for j in E if a[i, j]) for i in range(r)]
    free = [i for i in E if i not in pivots]
    radial = next(i for i in free if t[i])
    axes = sorted(set(free) - {radial})
    v = [
        [int(i == j) if i in free else -a[pivots.index(i), j] for i in E] for j in axes
    ]
    standard = [[int(i == j) for i in E] for j in pivots]
    factor = (
        Mat([[F[i, j] for j in pivots] for i in range(10)]).det()
        / Mat([t] + v + standard).det()
    )
    return v, factor


def eval_poly(T, t, regularize):
    edges = diags(T)
    L = laplacian(edges, t)
    M = Mat([r[1:] for r in L.tolist()[1:]])
    p = -Mat([[r[0]] for r in L.tolist()[1:]])
    U, D = L.det(), M.det()
    B = Mat(
        [
            [(t[edges.index((c, i + 3))] if (c, i + 3) in edges else 0) for c in (1, 2)]
            for i in I
        ]
    )
    adj = (
        M.inv() * D
        if D
        else Mat(
            [
                [
                    (-1) ** (i + j)
                    * Mat([[M[k, l] for l in J if l != i] for k in J if k != j]).det()
                    for j in J
                ]
                for i in J
            ]
        )
    )
    assert M * adj == Mat([[D * int(i == j) for j in J] for i in J])
    if regularize:
        assert D
        z = [[Q(0), Q(0)], [Q(1), Q(0)], [Q(0), Q(1)], [Q(0), Q(0)]] + M.solve(
            Mat(B.tolist()[1:])
        ).tolist()
        v = [Q(0)] * 3 + [Q(1)] + [r[0] for r in M.solve(p).tolist()]
        x, y = (
            D * Mat(B.tolist()[:1]) + p.transpose() * adj * Mat(B.tolist()[1:])
        ).tolist()[0]
        if not x:
            return None
        Y = [[U * z[i][0] + v[i] * x, z[i][1] - y * z[i][0] / x] for i in range(8)]
    else:
        assert U
        Y = [[Q(0), Q(0)], [Q(1), Q(0)], [Q(0), Q(1)]] + L.solve(B).tolist()

    def rows(points, d):
        return [
            [
                points[a + b - i][d] - points[i][d] if i in (a, b) else 0
                for a, b in edges
            ]
            for i in range(3, 8)
        ]

    F = Mat(rows(Y, 0) + rows(Y, 1))
    assert not any((F * Mat([t]).transpose()).entries())
    tangents, factor = coordinates_on_kernel(F, t)
    if tangents is None:
        return Q(0)
    succ = {u[(u.index(3) + 1) % 3]: u[(u.index(3) + 2) % 3] for u in T if 3 in u}
    nei = [min(succ)]
    while succ[nei[-1]] != nei[0]:
        nei.append(succ[nei[-1]])
    pairs = []
    for i, j in combinations(nei, 2):
        d = (Y[i][0] - Y[3][0]) * (Y[j][1] - Y[3][1]) - (Y[i][1] - Y[3][1]) * (
            Y[j][0] - Y[3][0]
        )
        pairs.append((edges.index(chord((3, i))), edges.index(chord((3, j))), d))
    A = sum(t[i] * t[j] * d for i, j, d in pairs)
    R, W, H = [], [], []
    for dt in tangents:
        dA = sum((dt[i] * t[j] + t[i] * dt[j]) * d for i, j, d in pairs)
        dl = laplacian(edges, dt)
        dm = Mat([r[1:] for r in dl.tolist()[1:]])
        dp = -Mat([[r[0]] for r in dl.tolist()[1:]])
        H.append(dm)
        if regularize:
            R.append((Mat(rows(z, 0)[1:]) * Mat([dt]).transpose() * (-D / x)).entries())
        else:
            R.append((D * dp - dm * adj * p).entries())
        W.append((2 * A * dp - dA * p).entries())
    K = {(k, l): H[k] * adj * H[l] for k, l in permutations(J, 2)}
    # K/K, K/R/R, four singles, each with zero or one replacement.
    total = Q(0)
    for order in permutations(J):
        k, l, m, n = order
        for rows_order in permutations(J):
            i, j, s, u = rows_order
            parity = sign(order) * sign(rows_order)
            # Each K block is symmetric under simultaneous reversal of its
            # two indices and two differential slots.
            c = K[k, l][i, j]
            if i < j and s < u and i < s:
                total += (
                    parity
                    * Q(3, 2)
                    * A
                    * (1 if regularize else U**2)
                    * c
                    * K[m, n][s, u]
                )
            if i < j and s < u:
                total += (
                    parity
                    * c
                    * (
                        6 * A * U * R[m][s] * R[n][u]
                        + D
                        / 2
                        * (1 if regularize else U)
                        * (W[m][s] * R[n][u] + R[m][s] * W[n][u])
                    )
                )
            if i < j < s < u:
                for q in range(-1, 4):
                    term = (
                        Q(36) * A * (U**2 if regularize else 1)
                        if q == -1
                        else 3 * D * (U if regularize else 1)
                    )
                    for a, h in enumerate(order):
                        term *= W[h][a] if a == q else R[h][a]
                    total += parity * term
    return total * factor * (1 if regularize else U**4)


def numerical_check(T):
    """Compare with the original normalized split chart on a positive fibre."""
    _, Y, W, dW = coordinates(6, T)
    edges = diags(T)
    t = [W[e] for e in edges]
    J0 = [[t[i], *dW[e][:4]] for i, e in enumerate(edges)]
    a, r = Mat(J0).transpose().rref()
    assert r == 5
    omit = {next(j for j in E if a[i, j]) for i in I}
    axes = sorted(set(E) - omit)
    basis = Mat([row + [int(i == j) for j in axes] for i, row in enumerate(J0)]).det()
    assert basis
    L = laplacian(edges, t)
    U = L.det()
    jacobian = []
    for c in (0, 1):
        rows = Mat(
            [
                [
                    Y[sum(edges[j]) - i][c] - Y[i][c] if i in edges[j] else 0
                    for j in axes
                ]
                for i in range(3, 8)
            ]
        )
        jacobian.extend(L.solve(rows).tolist())
    positions = Mat(jacobian).det()
    data = chart(6, T)
    (base, extra), _ = finite(data, Q(1))
    p = eval_poly(T, t, False)
    h = sum(w for e, w in W.items() if 3 in e)
    assert p and p == eval_poly(T, t, True)
    assert p * basis == h**2 * (6 * data[-2] * base + extra) * positions * U**10
    return t, p


def polar_checks(T, t):
    """Make precisely one determinant zero by varying one chord."""
    edges = diags(T)

    def div(z):
        L = laplacian(edges, z)
        return L.det(), Mat([r[1:] for r in L.tolist()[1:]]).det()

    records = []
    for j, name in enumerate(("U", "D")):
        proof = []
        for i in E:
            v = t.copy()
            v[i] = Q(0)
            a = div(v)[j]
            v[i] = Q(1)
            b = div(v)[j] - a
            if j and 3 in edges[i] and edges[i][0] < 3:
                assert not b
                continue
            assert a and b
            v[i] = -a / b
            w = div(v)
            assert not w[j] and w[1 - j]
            value = eval_poly(T, v, j == 0)
            assert value
            proof.append([i, str(v[i]), str(value)])
        # Hash includes all values. Store the first specialization in full.
        records.append(
            dict(
                divisor=name,
                checks=len(proof),
                first=proof[0],
                digest=sha256(json.dumps(proof).encode()).hexdigest(),
            )
        )
    return records


def main():
    records = []
    for T, members in orbits():
        t, p = numerical_check(T)
        records.append(
            dict(
                disks=members,
                edges=["".join(map(str, e)) for e in diags(T)],
                orientation=orientation(T),
                value=str(p),
                poles=polar_checks(T, t),
            )
        )
    print(json.dumps(dict(degree=37, dimension=21, orbits=records), indent=2))


if __name__ == "__main__":
    main()
