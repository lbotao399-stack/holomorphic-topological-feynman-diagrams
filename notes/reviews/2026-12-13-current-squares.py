"""Current Jacobians on the two square-supported source graphs."""

from hashlib import sha256
from itertools import combinations, product
from math import prod, isqrt
import json
from flint import nmod_mat as Mod, fmpz_mpoly_ctx, fmpz_mat as Z
import verify_20261213_bulk3_angular as base

P = 1000081
check = base.check
units = [[int(i == j) for j in range(3)] for i in range(3)] + [[-1] * 3]


def polynomial():
    """Adjugate coefficients, before and after the opposite-orientation identity."""
    C = fmpz_mpoly_ctx.get(("m", "n", "p", "q"))
    m, n, p, q = C.gens()
    F = [[1 - m, m, -q], [1 - n, 0, -q], [0, 1 - p, p - q]]

    def adj(i, j):
        u, v = sorted({0, 1, 2} - {i})
        r, s = sorted({0, 1, 2} - {j})
        return (-1) ** (i + j) * (F[r][u] * F[s][v] - F[r][v] * F[s][u])

    G = [[adj(i, j) for i in range(3)] for j in range(3)]
    G.append([-sum(row[i] for row in G) for i in range(3)])
    D = n * (1 - m) * (1 - p) * q - m * (1 - n) * (1 - q) * p
    for i, row in enumerate(F):
        check(
            [sum(v * w for v, w in zip(g, row)) for g in G]
            == [D * u[i] for u in units],
            "Adjugate",
        )
    rows = [(D * a * b * c * d).to_dict() for a, b, c, d in product(*G)]
    cols = sorted(set().union(*rows))
    A = Z([[u.get(k, 0) for k in cols] for u in rows])
    tuples = list(product(range(3), repeat=4))
    rel = [
        -sum(
            prod(units[j][k] for j, k in zip(assignment, idx))
            for assignment in [(0, 3, 1, 2), (1, 0, 2, 3)]
        )
        for idx in tuples
    ]
    first = rel.index(1)
    B = Z(
        [
            [A[i, j] - c * A[first, j] for j in range(A.ncols())]
            for i, c in enumerate(rel)
        ]
    )
    initial, reduced = A.rank(), B.rank()
    check((initial, reduced) == (47, 46), "Exact dimensions")
    return dict(
        terms=len(cols),
        unconstrained=initial,
        after_identity=reduced,
        relation=[list(t) for t, v in zip(tuples, rel) if v],
        matrix_sha256=base.digest([[int(x) for x in row] for row in B.tolist()]),
    )


def layout(index):
    data = base.DATA[index]
    check(data["S0"] == [8, 9, 10, 11], "Source frame")
    # First two paths meet at 3, and last two at d.
    a, b, c, d = (3, 5, 6, 7) if index == 289 else (3, 5, 7, 6)
    chain = [(a, b), (a, c), (b, d), (c, d)]
    edges = list(map(tuple, data["edges"]))
    segments = [
        tuple(edges.index(tuple(sorted((v, i + 8)))) for v in path)
        for i, path in enumerate(chain)
    ]
    singles = [j for j, e in enumerate(edges) if max(e) < 8]
    check(
        sorted([v for row in segments for v in row] + singles) == list(range(16)),
        "Coverage",
    )
    old = [edges[j] for j in singles] + chain
    return edges, old, segments, singles, [a, b, d, c]


def incidence(edges):
    vertices = sorted(set(sum(edges, ())))
    inc = base.incidence(edges, vertices)
    tree = []
    chords = []
    for j in range(len(edges)):
        if Mod([inc[k] for k in tree + [j]], P).rank() > len(tree):
            tree.append(j)
        else:
            chords.append(j)
    return Mod(inc, P), tree, chords


def inv(x):
    return pow(int(x), -1, P)


def labelled(edges):
    """Direct grounded solve, differentiating in all but the last log length."""
    B, _, chords = incidence(edges)
    injections = Mod([[int(v == 8 + i) for i in range(3)] for v in range(11)], P)

    def compute(t):
        W = Mod(
            [[int(z) * inv(x) % P for z in row] for x, row in zip(t, B.tolist())], P
        )
        transfer = W * (B.transpose() * W).inv()
        y = transfer * injections
        solve = transfer * B.transpose()
        jac = Mod(
            [
                [(int(solve[h, j]) - int(h == j)) * int(y[j, k]) % P for j in range(15)]
                for h in chords
                for k in range(3)
            ],
            P,
        )
        return int(jac.det())

    return compute


def reduced(old, vertices):
    """Test both cyclic determinants separately in a second cycle convention."""
    B, tree, chords = incidence(old)
    invT = Mod([B.tolist()[j] for j in tree], P).inv()
    block = -Mod([B.tolist()[j] for j in chords], P) * invT
    cycles = [
        [
            int(e == j) if e in chords else int(block[r, tree.index(e)])
            for e in range(12)
        ]
        for r, j in enumerate(chords)
    ]
    frame = Mod(
        [units[vertices.index(i)] if i in vertices else [0] * 3 for i in range(7)], P
    )

    def evaluate(t):
        W = Mod(
            [[int(z) * inv(x) % P for z in row] for x, row in zip(t, B.tolist())], P
        )
        y = (W * (B.transpose() * W).inv() * frame).tolist()

        def column(j, v):
            return [int(v[i]) * r[j] % P for r in cycles for i in range(3)]

        length = [column(j, y[j]) for j in range(1, 12)]

        def det(order):
            return int(
                Mod(
                    length
                    + [column(j, units[h]) for j, h in enumerate(order, start=8)],
                    P,
                ).det()
            )

        positive = det((0, 3, 1, 2))
        reverse = det((1, 0, 2, 3))
        check((positive + reverse) % P == 0, "Cyclic determinants")
        return positive

    return evaluate


def sample(tag, i, j):
    key = f"source-square/{tag}/{i}/{j}".encode()
    return 1 + int.from_bytes(sha256(key).digest(), "big") % 32768


def lower(index):
    edges, old, segments, singles, vertices = layout(index)
    solve = labelled(edges)
    check_two = reduced(old, vertices)
    shares = [
        [sample("shares", i, j) * inv(32769) % P for j in range(4)] for i in range(46)
    ]
    data = []
    cyclic = []
    for i in range(46):
        row = []
        lengths = [sample("lengths", i, j) for j in range(12)]
        cyclic.append(check_two(lengths))
        for x in shares:
            t = [0] * 16
            for j, v in zip(singles, lengths):
                t[j] = v
            for (j, k), r, v in zip(segments, lengths[8:], x):
                t[j], t[k] = r * v % P, r * (1 - v) % P
            row.append(solve(t) * inv(prod(v * (1 - v) for v in x)) % P)
        data.append(row)
    m = Mod(data, P)
    check(m.det() and all(cyclic), "Nontrivial tests")
    return dict(
        index=index,
        paths=segments,
        jacobians=len(data) ** 2,
        minor=int(m.det()),
        cyclic_pairs=len(cyclic),
        separate_nonzero=sum(bool(c) for c in cyclic),
        matrix_sha256=base.digest(data),
    )


def results():
    check(all(P % j for j in range(2, isqrt(P) + 1)), "Prime")
    return dict(prime=P, upper=polynomial(), lower=[lower(i) for i in (289, 334)])


if __name__ == "__main__":
    print(json.dumps(results(), sort_keys=True, indent=1))
