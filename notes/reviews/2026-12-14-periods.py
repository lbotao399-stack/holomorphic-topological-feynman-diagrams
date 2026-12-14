"""Unit angular integrals via the original nineteen-segment coframe."""

from pathlib import Path
from flint import fmpz_mat as Z, fmpq_mat as Q, fmpq
from collections import Counter
from itertools import combinations, product
from math import factorial, prod, lcm, comb
from functools import cache
from fractions import Fraction as F
import json, sys

root = Path(__file__).resolve().parents[2] / "explore"
sys.path.insert(0, str(root / "ht-families/verify"))
import vcore

G = json.loads(
    (root / "five-d-cs-costello/order-six/census/graphs_10.json").read_text()
)


def integral(A):
    a = A.tolist()
    d = lcm(*(int(k.denominator) for v in a for k in v))
    return Z([[int(k * d) for k in v] for v in a]), d


def sign(row):
    return (-1) ** sum(i > j for i, j in combinations(row, 2))


def pairings(row):
    if not row:
        yield ()
    else:
        for i in range(1, len(row)):
            for r in pairings(row[1:i] + row[i + 1 :]):
                yield ((row[0], row[i]),) + r


pairs = list(pairings(tuple(range(6))))
orient = [sign([i for a in r for i in a]) for r in pairs]


def pf(M):
    # antisymmetric slot pair times three, then signed pairing of tangent labels
    minors = []
    for i, j in combinations(range(6), 2):
        B = M[i][j]
        minors.append([int(B[k, l] - B[l, k]) for k, l in combinations(range(6), 2)])
    ids = {kl: i for i, kl in enumerate(combinations(range(6), 2))}
    rows = [[minors[ids[kl]] for kl in r] for r in pairs]
    total = 0
    for q, row in zip(orient, rows):
        for t, cols in zip(orient, pairs):
            i, j, k = map(ids.get, cols)
            a, b, c = row
            total += (
                q
                * t
                * (
                    a[i] * (b[j] * c[k] + b[k] * c[j])
                    + a[j] * (b[i] * c[k] + b[k] * c[i])
                    + a[k] * (b[j] * c[i] + b[i] * c[j])
                )
            )
    return total


def original(graph, word):
    paths = G[graph]["chains"]
    edges = [x for p in paths for x in zip(p, p[1:])]
    V = vcore.Net(14, tuple(edges))
    C = Z(V.cycle_basis())
    B = Z(V.Bmat())
    P = Z(
        [[0, 0]] * 10
        + [[int(w == 0) - int(w == 1), int(w == 2) - int(w == 3)] for w in word[:3]]
    )

    def evaluate(counts):
        n = iter(counts)
        t = []
        for p in paths:
            a = [next(n) + 1 for j in p[1:-1]]
            t += a + [12 - sum(a)]
        assert min(t) > 0
        resistance = Z([[a * (i == j) for j in range(19)] for i, a in enumerate(t)])
        U, remainder = divmod(int((C * resistance * C.transpose()).det()), 12**6)
        assert remainder == 0
        K = Q(resistance).inv() * B
        currents = K * (B.transpose() * K).inv() * P
        L = Q(
            [
                [C[i, e] * currents[e, j] for e in range(18)]
                for j in range(2)
                for i in range(6)
            ]
        )
        reduced, rank = L.rref()
        if rank < 12:
            return F(0), U
        pivot = [next(i for i, x in enumerate(row) if x) for row in reduced.tolist()]
        rest = [i for i in range(18) if i not in pivot]
        det = Q([[L[i, j] for j in pivot] for i in range(12)]).det()
        tangent, scale = integral(
            Q(
                [
                    [
                        (-reduced[pivot.index(i), j] if i in pivot else int(i == j))
                        for i in range(19)
                    ]
                    for j in rest
                ]
            )
        )
        assert not any(
            (
                L
                * Q([[tangent[i, j] for j in range(18)] for i in range(6)]).transpose()
            ).entries()
        )
        dM = [
            Z([[x * v for x, v in zip(r, s)] for r in C.tolist()]) * C.transpose()
            for s in tangent.tolist()
        ]
        inverse, factor = integral(12 * Q(C * resistance * C.transpose()).inv())
        matrix = [[a * inverse * b for b in dM] for a in dM]
        value = (
            -F(int(det.numerator), int(det.denominator))
            * sign(pivot + rest)
            * pf(matrix)
            * U**5
            * F(12, 8 * t[-1] * scale**6 * factor**3)
        )
        return value, U

    return evaluate


@cache
def integrals(keys):
    poly = [F(1)]
    for q in keys:
        a = [F(1)]
        for j in range(1, q + 1):
            a = [
                (a[i - 1] * F(12, j) if i else 0) - (a[i] if i < len(a) else 0)
                for i in range(len(a) + 1)
            ]
        acc = [F() for _ in range(q + len(poly))]
        for i, v in enumerate(poly):
            for j, x in enumerate(a):
                acc[i + j] += v * x * factorial(j)
        poly = acc
    return sum(v / factorial(i + len(keys)) for i, v in enumerate(poly))


@cache
def weights(profile):
    w = Counter()
    for ex in product(range(9), repeat=4):
        if sum(ex) > 8:
            continue
        f = F(1)
        i = 0
        for n in profile:
            f *= integrals(ex[i : i + n])
            i += n
        for p in product(*(range(j + 1) for j in ex)):
            w[p] += (
                f * (-1) ** (sum(ex) - sum(p)) * prod(comb(x, y) for x, y in zip(ex, p))
            )
    assert sum(w.values()) == F(1, prod(map(factorial, profile)))
    return {k: v for k, v in w.items() if v}


def test(j, w):
    profile = tuple(len(p) - 2 for p in G[j]["chains"] if len(p) > 2)
    W = weights(profile)
    f = original(j, w)
    vals = {k: f(k) for k in W}
    (u,) = {z[1] for z in vals.values()}
    value = sum(v * vals[k][0] for k, v in W.items())
    return dict(
        graph=j, word=w, profile=profile, nodes=len(W), tree=u, integral=str(value)
    )


if __name__ == "__main__":
    checks = [
        test(j, w)
        for j, w in [
            (62, [0, 3, 1, 2]),
            (62, [0, 2, 3, 1]),
            (70, [0, 3, 1, 2]),
            (515, [0, 1, 2, 3]),
            (515, [0, 3, 1, 2]),
            (474, [0, 3, 1, 2]),
            (481, [0, 3, 1, 2]),
        ]
    ]
    print(json.dumps(checks, indent=2))
