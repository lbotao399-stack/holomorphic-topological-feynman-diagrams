"""Grounded odd determinant and quadratic cubature for the shifted point hexagon."""

from fractions import Fraction as Q
from itertools import combinations, permutations
from math import factorial
import json

from flint import fmpz_mat, fmpq_mpoly_ctx, fmpq
from collections import defaultdict
from functools import cache
from math import comb

v5 = range(5)
edges = range(6)


def W(t, p, j, vector):
    # All currents multiplied by the sum of the weights.
    S = sum(t)
    h = [[sum(row[k] for row in p[:a]) for k in v5] for a in edges]
    y = [[S * h[a][k] - sum(t[b] * h[b][k] for b in edges) for k in v5] for a in edges]
    assert all(not sum(z * u for z, u in zip(row, t)) for row in zip(*y))
    D = int(fmpz_mat(p).det())
    for a in edges:
        assert (-1) ** a * int(fmpz_mat(y[:a] + y[a + 1 :]).det()) == t[a] * D * S**4
    # Six auxiliary odd variables precede the vertex-major twenty-five.
    rows = []
    for a in edges:
        for k in v5:
            rows.append(
                [int(b == a) * y[a][k] for b in edges]
                + [
                    int(i == k) * (int(u == a) - int(u == (a + 1) % 6))
                    for u in range(1, 6)
                    for i in v5
                ]
            )
    rows.append([0] * 6 + [int(u == j) * w for u in range(1, 6) for w in vector])
    odd = Q(int(fmpz_mat(rows).det()), S**6)
    assert odd == -Q(D, S**2) * sum(
        t[a] * sum(x * w for x, w in zip(y[a], vector)) for a in range(j, 6)
    )
    return -D * odd


def nodes():
    for a in edges:
        yield [int(i == a) for i in edges], Q(-1, 14)
    for a, b in combinations(edges, 2):
        yield [int(i in (a, b)) for i in edges], Q(2, 21)


def fixture(p, vector):
    total = 0
    for order in permutations(v5):
        j = order.index(4) + 1
        a = [p[i] for i in order]
        total += sum(w * W(t, a, j, vector) for t, w in nodes())
        # Interior check with six distinct resistances
        W(range(1, 7), a, j, vector)
    total /= 2 * factorial(5)
    assert total == Q(int(fmpz_mat(p).det()) ** 2, 24) * sum(
        z * sum(r) for z, r in zip(vector, zip(*p, p[4]))
    )
    return str(total)


def flows(g):
    """Exact angular moment using connected and split tree sums.
    h,q are the exit difference and terminal exit in prefix units.
    z is the formal voltage marker times the voltage of the last node.
    """
    ctx = fmpq_mpoly_ctx.get(("h", "q", "z", "l", "b"))
    h, q, z, l, b = ctx.gens()

    def f(x, y, u, v):
        return (x * x + x * y + y * y) / 3 + z * (
            (3 * x * x + 2 * x * y + y * y) * u + (x * x + 2 * x * y + 3 * y * y) * v
        ) / 12

    def step(fS, fT):
        A = b * fT + (1 - b) * (1 - l) * fS
        B = (1 - b) * l
        C = fT * (1 - l) * fS
        D = fT * l
        return [
            [A * A, 2 * A * B, B * B],
            [A * C, A * D + B * C, B * D],
            [C * C, 2 * C * D, D * D],
        ]

    def init(a):
        f0 = f(h, a - q, 1, 0)
        return [ctx.constant(1), f0, f0 * f0]

    @cache
    def beta(u, v):
        return fmpq(factorial(u) * factorial(v), factorial(u + v + 1))

    def transfer(i, seen, new, S):
        x = l * h + (1 - l) * (seen - q)
        fS = f(x, h, l, 1)
        fT = f(h, new - q, 1, 0)
        P = [p.compose(x, q, z * l, l, b) for p in S]
        out = []
        for k, row in enumerate(step(fS, fT)):
            nxt = defaultdict(fmpq)
            d = 4 * (g - i - 1) - 2 * k
            if d >= 0:
                for (t, r, u, j, w), coeff in sum(
                    a * p for a, p in zip(row, P)
                ).terms():
                    if u > 1:
                        continue
                    # Replacing h,q by c h,c q costs c to this total exponent
                    # including every unfinished factor. Integrate b and l directly.
                    n = d + t + r
                    nxt[t, r, u, 0, 0] += (
                        coeff
                        * beta(2 * i + 1 + w + seen * n, 2 + new * n)
                        / (j + 2 * (g - i) - 1)
                    )
            out.append(ctx.from_dict(nxt))
        return out

    S = [init(0), init(1)]
    for i in range(g):
        out = []
        for seen, new in [(0, 0), (0, 1), (1, 0)]:
            out.append(transfer(i, seen, new, S[seen]))
        S = out[0], [p + q for p, q in zip(out[1], out[2])]
    v = sum(coeff for (t, r, u, j, w), coeff in S[1][0].terms() if not t and u == 1)
    return v * factorial(g) ** 3 * factorial(4 * g) / (2 * g * (g + 1))


def tilted(g):
    """Check arbitrary tilt, including momentum of the flux normal to the brane."""
    V = [
        [1, 0, 0, 0, 2],
        [0, 1, 0, 0, 0],
        [0, 0, 1, 0, 0],
        [0, 0, 0, 1, 0],
        [0, 0, 3, -5, 7],
    ]
    assert fmpz_mat(V).det() == 7
    # The differentiated direction at the marked point is still normal one.
    assert [v[2] for v in V] == [0, 0, 1, 0, 3]
    # At x=0 evaluate the two derivatives on the tilted donor by
    # expanding the power before differentiation, then pair with w3^k.
    ans = []
    for j in range(2 * g + 1):
        t = Q(comb(j + 2, 2) * factorial(2) * 2**j, factorial(j + 2))
        k = 2 * g - j
        lhs = t * factorial(2 * g)
        rhs = (-1) ** j * 2**j * comb(2 * g, j) * (-1) ** k * factorial(k)
        assert lhs == rhs
        ans.append((-1) ** j * comb(2 * g, j))
    return ans


if __name__ == "__main__":
    points = list(nodes())
    assert sum(w for t, w in points) == 1
    for i in edges:
        for j in edges:
            assert sum(w * t[i] * t[j] / sum(t) ** 2 for t, w in points) == Q(
                1 + (i == j), 42
            )
    E = [[int(i == j) for j in v5] for i in v5]
    data = [fixture(E, E[1])]
    p = [
        [1, 2, 3, 4, 5],
        [3, 1, 0, 2, -2],
        [-2, 1, 5, 7, 9],
        [0, 0, 6, 0, 3],
        [0, 0, 1, 3, 1],
    ]
    data.append(fixture(p, E[1]))
    # General vector tests the double contribution of its own momentum.
    v = [2, -3, 1, 2, 3]
    p[4] = [1, 0, 1, 1, 3]
    data.append(fixture(p, v))
    assert all(Q(x) for x in data)
    moment = Q(2 * factorial(2), factorial(4))
    assert moment == Q(1, 6)
    angular = [flows(g) for g in range(1, 7)]
    assert all(x > 0 for x in angular)
    assert angular[:3] == [
        fmpq(13, 1260),
        fmpq(30829, 6174630),
        fmpq(223241257516777, 7724790437364000),
    ]
    print(
        json.dumps(
            dict(
                nodes=len(points),
                minors=6 * 22 * 120 * 3,
                odd=22 * 120 * 3,
                values=data,
                normal_class=str(moment / 2),
                angular=list(map(str, angular)),
                tilt_unit=[tilted(g) for g in range(1, 7)],
            ),
            indent=1,
        )
    )
