"""Grounded density checks and a square endpoint response on permutation words."""

from itertools import permutations, product
from math import factorial, prod, comb
from pathlib import Path
from hashlib import sha256
import sys, json
from flint import fmpq as Q, fmpq_mat as Matrix, nmod_mat

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "explore/circuit-general/source-support"))
import verify

P = 1000000007


def routing(n, H):
    target = 1 + n * (H - 1)
    E = [(0, target)]
    F = [[0] * H]
    for j in range(n):
        nodes = [0, *range(j * (H - 1) + 1, (j + 1) * (H - 1) + 1), target]
        E.extend(zip(nodes, nodes[1:]))
        groups = [i for i in range(n) if i != j] + [None] * (H - 2 * n + 2)
        flows = []
        for a, i in enumerate(groups):
            for sign in ([1, -1] if i is not None else [0]):
                flows.append(
                    [sign * int(x == i) for x in range(n)]
                    + [int(b == a) for b in range(H - n)]
                )

        def test():
            return Matrix(
                [[x - y for x, y in zip(f, flows[-1])] for f in flows[:-1]]
                + [[int(x == j) for x in range(H)]]
            ).det()

        if test() < 0:
            flows[0], flows[1] = flows[1], flows[0]
        assert test() == 2 ** (n - 1)
        F += flows
    return E, F


def sign(n, H):
    return (-1) ** (comb(n, 2) * comb(H, 2))


def charts(n, H):
    E, F = routing(n, H)
    B = verify.incidence(E)
    src = B.transpose() * Matrix(F)
    assert src.rank() == H
    data = []
    for k in range(1, 4):
        # Strictly increasing times within a pair.
        t = [Q(1)] + [Q((i + k) ** 2 + 3 * k * i) for i in range(1, n * H + 1)]
        R = [sum(t[1 + j * H : 1 + (j + 1) * H]) for j in range(n)]
        u = 1 / (1 + sum(1 / r for r in R))
        X = [
            sum(
                sum(t[i] * F[i][a] for i in range(1 + j * H, 1 + (j + 1) * H)) / R[j]
                for j in range(n)
            )
            for a in range(H)
        ]
        D, U, Y = verify.solve(E, t, F)
        assert Y.tolist()[0] == [u * x for x in X]
        assert U == prod(R) / u
        j = prod((r ** (H + 1)) / u for r in R) / u
        expected = sign(n, H) * 2 ** (n * (n - 1)) * u ** (H - 1) * prod(X[:n])
        assert D and D * j == expected
        data.append(str(expected))
    return sha256(json.dumps(data).encode()).hexdigest()


def pairs(n, H):
    # At each path allocate any subset of the still missing paired powers.
    values = {0: Q(1)}
    for j in range(n):
        nextval = {}
        for used, r in values.items():
            for x in range(1 << n):
                if x & (used | (1 << j)):
                    continue
                nextval[used | x] = nextval.get(used | x, Q(0)) + r * Q(
                    2 ** x.bit_count(), factorial(H - 1 + 2 * x.bit_count())
                )
        values = nextval
    result = (
        values[(1 << n) - 1]
        * sign(n, H)
        * 2 ** (n * (n - 1))
        * Q(factorial(H + n - 1), factorial(H + 2 * n - 1))
    )
    return result


def matrix(n, H):
    # Non-direct testing paths are all distinct, making the u integral depend only on the match count.
    seq = list(permutations(range(n)))
    weights = [
        Q(factorial(H - 1))
        * sum(
            Q((-1) ** m * comb(s, m), factorial(H - 1 + 2 * n - m))
            for m in range(s + 1)
        )
        for s in range(n + 1)
    ]
    rows = [
        (f, Q(1, prod(factorial(H - 1 + 2 * f.count(j)) for j in range(n))))
        for f in product(range(n), repeat=n)
        if all(j != i for i, j in enumerate(f))
    ]
    direct = (
        sign(n, H)
        * 2 ** (n * n)
        * sum(q for _, q in rows)
        * Q(factorial(H + n - 1), factorial(H + 2 * n - 1))
    )
    assert direct == pairs(n, H)
    entries = {}
    for order in seq:
        entries[order] = (
            sign(n, H)
            * 2 ** (n * n)
            * sum(q * weights[sum(i == j for i, j in zip(order, f))] for f, q in rows)
        )
    M = []
    for order in seq:
        row = []
        for color in seq:
            x = entries[tuple(order[color.index(i)] for i in range(n))]
            row.append(int(x.p) * pow(int(x.q), -1, P) % P)
        M.append(row)
    mat = nmod_mat(M, P)
    assert mat.rank() == factorial(n) and mat.det()
    return dict(
        n=n,
        H=H,
        charts=charts(n, H),
        order=n,
        direct=str(direct),
        rank=mat.rank(),
        det=int(mat.det()),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                prime=P,
                results=[
                    matrix(n, H)
                    for n in range(2, 6)
                    for H in range(2 * n - 2, 2 * n + 1)
                ],
            ),
            sort_keys=True,
            indent=1,
        )
    )
