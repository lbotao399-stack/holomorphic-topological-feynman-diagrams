"""Eliminate the six edge variables with independent left and right endpoint generators."""

from itertools import product
from random import Random
from flint import fmpq as Q, fmpq_mat as Mat
import json


def trial(t, p, A, B, seq):
    S = sum(t)
    D = Mat(p).det()
    assert D
    T = [Q(v, S) for v in t]
    h = [[sum(row[i] for row in p[:e]) for i in range(5)] for e in range(6)]
    y = [
        [h[e][i] - sum(u * c[i] for u, c in zip(T, h)) for i in range(5)]
        for e in range(6)
    ]
    assert all(sum(T[e] * y[e][i] for e in range(6)) == 0 for i in range(5))
    # Marked displacements independently by interpolation along the open chain.
    for i in range(5):
        assert sum(sum(T[j:]) * row[i] for j, row in enumerate(p, 1)) == -y[0][i]
        assert sum(sum(T[:j]) * row[i] for j, row in enumerate(p, 1)) == y[5][i]
    assert all((-1) ** e * Mat(y[:e] + y[e + 1 :]).det() == D * T[e] for e in range(6))
    ext = [(0, i) for i in A] + [(6, i) for i in B]
    slots = ext + list(product(range(1, 6), range(5)))
    direct = [
        [v * (f == e) for f in range(6)]
        + [int(i == j) * ((w == e) - (w == e + 1)) for w, j in slots]
        for e, row in enumerate(y)
        for i, v in enumerate(row)
    ]
    for node, V in seq:
        direct.append([0] * 6 + [V[i] * (w == node) for w, i in slots])
    lhs = Mat(direct).det()
    # Solve for substitutions by assigning each endpoint component in turn.
    cols = []
    for end, i in ext + [(9, 0)]:
        L = [int(end == 0 and j == i) for j in range(5)]
        R = [int(end == 6 and j == i) for j in range(5)]
        d = (
            [0]
            + Mat(p).transpose().solve(Mat([[b - a] for a, b in zip(L, R)])).entries()
            + [0]
        )
        sc = [d[e] - d[e + 1] + T[e] * (end == 9) for e in range(6)]
        nodes = [L]
        for row, u in zip(y, sc):
            nodes.append([z + u * j for z, j in zip(nodes[-1], row)])
        assert nodes[-1] == R
        cols.append([sum(z * u for z, u in zip(nodes[w], V)) for w, V in seq])
    rhs = D * Mat(cols).det()
    assert lhs == rhs, (lhs, rhs, A, B, t)
    return lhs


def samples():
    rng = Random(196841)
    profile = []
    for a, b in product(range(6), repeat=2):
        cases = []
        for t in ([1, 1, 1, 1, 1, 1], [2, 3, 5, 7, 11, 13], [1, 0, 1, 0, 1, 1]):
            for _ in range(30):
                p = [[rng.randrange(-4, 5) for i in range(5)] for j in range(5)]
                if not Mat(p).det():
                    continue
                A = sorted(rng.sample(range(5), a))
                B = sorted(rng.sample(range(5), b))
                seq = []
                for j in range(a + b + 1):
                    w = j % 5 + 1
                    v = [rng.randrange(-3, 4) for i in range(5)]
                    k = next(i for i, x in enumerate(p[w - 1]) if x)
                    V = [p[w - 1][k] * z for z in v]
                    V[k] -= sum(x * z for x, z in zip(p[w - 1], v))
                    assert not sum(x * z for x, z in zip(p[w - 1], V))
                    seq.append((w, V))
                value = trial(t, p, A, B, seq)
                if value:
                    break
            assert bool(value) == (max(a, b) < 5)
            cases.append(str(value))
        profile.append([a, b, cases])
    return profile


if __name__ == "__main__":
    profiles = samples()
    print(
        json.dumps(
            dict(
                nonzero=sum(1 for a, b, d in profiles for x in d if x != "0"),
                tests=profiles,
            ),
            indent=1,
        )
    )
