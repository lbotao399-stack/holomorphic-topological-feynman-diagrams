"""Signed transfer across one shared dipole edge and arbitrary branch moments."""

from fractions import Fraction as F
from math import factorial, prod, comb
from itertools import combinations, product
from pathlib import Path
import sys, json
from flint import fmpq_mat as Matrix, fmpq as Q
import verify

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "nonSP/verify/k4_periods"))
import kernel


def beta(args):
    return F(prod(factorial(a - 1) for a in args), factorial(sum(args) - 1))


def tetra(i):
    return (
        [(0, 3), (0, 1), (0, 2), (1, 4), (4, 2), (1, 3), (2, 3)],
        [(1, 0), (0, i), (0, i), (-1, -1 - 2 * i), (0, 1)],
    )


def diamond():
    return (
        [(0, 3), (0, 1), (0, 2), (2, 1), (1, 3)],
        [(1, 1), (0, 1), (0, -2), (-1, 0)],
    )


def paths(H, n):
    g = 1 + n * (H - 1)
    E = [(0, g)]
    data = []
    for i in range(n):
        row = [0, *range(1 + i * (H - 1), 1 + (i + 1) * (H - 1)), g]
        E.extend(zip(row, row[1:]))
        data.extend(
            [[0] + [int(j == k) * (i + 2) for k in range(H - 1)] for j in range(H - 1)]
        )
    return E, [
        [1] + [0] * (H - 1),
        *data,
        [-1] + [-sum(x[j] for x in data) for j in range(1, H)],
    ]


def current(E, src, t):
    B = verify.incidence(E)
    F = B * (B.transpose() * B).inv() * Matrix(src[:-1])
    assert B.transpose() * F == Matrix(src[:-1])
    return verify.solve(E, t, F.tolist())


def join(blocks, offset):
    H = len(blocks[0][1][0])
    n = [(len(E) - 1) // H for E, s in blocks]
    N = 1 + sum(len(s) - 2 for E, s in blocks)
    E = [(0, N)]
    s = [
        [int(i == 0 and j == 0) - int(i == N and j == 0) for j in range(H)]
        for i in range(N + 1)
    ]
    v = 1
    info = []
    for edges, data in blocks:
        a, b = edges[0]
        idx = {a: 0, b: N}
        for k, row in enumerate(data):
            if k not in idx:
                idx[k] = v
                v += 1
            for j in range(1, H):
                s[idx[k]][j] += row[j]
        j0 = len(E)
        E.extend((idx[c], idx[d]) for c, d in edges[1:])
        info.append((j0, len(E), idx))
    t = [Q(1)] + [Q((j + offset) ** 3 + j * offset + 7) for j in range(1, len(E))]
    D, U, Y = current(E, s, t)
    assert D and Y[0, 0] > 0, (E, t, D)
    sign = (-1) ** (comb(H, 2) * sum(x * y for x, y in combinations(n, 2)))
    expected = sign * Y[0, 0] ** (H + sum(n))
    target = [Q(0)] * H
    for (edges, data), (start, stop, idx), r in zip(blocks, info, n):
        d, u, y = current(edges, data, [Q(1)] + t[start:stop])
        w = y[0, 0]
        expected *= d / w ** (H + r)
        ratio = Y[0, 0] * (1 - w) / w
        a, b = edges[0]
        first = sum(
            (
                Y[e, 0] * (int(E[e][0] == 0) - int(E[e][1] == 0))
                for e in range(start, stop)
            ),
            Q(0),
        )
        assert first == ratio
        for k in range(H):
            target[k] += y[0, k] / w
            for e in range(start, stop):
                j = e - start + 1
                assert Y[e, 0] * w == y[j, 0] * Y[0, 0]
                assert (
                    Y[e, k] - Y[e, 0] * Y[0, k] / Y[0, 0]
                    == y[j, k] - y[j, 0] * y[0, k] / w
                )
    assert D == expected
    target[0] = Q(1)
    assert [Y[0, j] / Y[0, 0] for j in range(H)] == target
    return [str(D), str(U), str(Y[0, 0])]


def one():
    rows = []
    for i in range(4):
        E, s = tetra(i)
        assert kernel.evaluate(E, s) == (0, 0)
        r = kernel.evaluate(E, s, [(3, 0)])
        assert r == (F(1, 4320) + F(19 * i * (i + 1), 4200), -F(i * (i + 1), 350))
        rows.append(list(map(str, r)))
    E, s = diamond()
    G = kernel.G(4, E)
    trees = kernel.tree_flows(G, s)
    terms = kernel.numerator(G, s, trees)
    assert terms == {(1, 1, 0, 1, 0): 2, (1, 1, 1, 0, 0): -2}
    plan = kernel.plan_generic(kernel.Graph(4, E))
    checks = []
    for e, j in product(range(5), range(2)):
        val = sum(
            c
            * T[e][j]
            * kernel.sp_monomial(
                tuple(u + int(k in M) for k, u in enumerate(X)), 5, plan
            )
            for X, c in terms.items()
            for M, T in trees.items()
        )
        checks.append(str(val))
    assert checks == ["0", "-1/72", "0", "-1/36", "0", "1/24", "0", "1/24", "0", "1/72"]
    return dict(tetra=rows, diamond=checks)


def main():
    examples = []
    for m in range(1, 13):
        sign = (-1) ** comb(m, 2)
        exact = sign * beta([2] + [4] * m) / (beta([2, 4]) * 4320) ** m
        assert exact == F(sign, 36**m * factorial(4 * m + 1))
        direct = beta([2 + m] + [2] * m) * factorial(m) / (-72 * beta([3, 2])) ** m
        assert direct == F(
            (-1) ** m * factorial(m) * factorial(m + 1), factorial(3 * m + 1) * 6**m
        )
        examples.append(dict(blocks=m, tetra=str(exact), diamond=str(direct)))
    cases = [[tetra(0)] * m for m in range(2, 7)] + [
        [diamond()] * m for m in range(2, 7)
    ]
    cases.extend([[diamond(), tetra(i), paths(2, 2)] for i in (1, 2, 3)])
    cases.extend(
        [[paths(H, j) for j in (1, 2, 3)[:m]] for H in range(2, 6) for m in (2, 3)]
    )
    data = [join(row, k) for row in cases for k in (1, 2, 3)]
    print(
        json.dumps(
            dict(
                single=one(),
                examples=examples,
                charts=len(data),
                digest=verify.digest(data),
            ),
            indent=1,
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    main()
