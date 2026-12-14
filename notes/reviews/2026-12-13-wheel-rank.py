"""Symbolic wheel minors, original cuts, and the field of a failing direction."""

from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
import json
from math import gcd, lcm, prod
from pathlib import Path
from flint import fmpz_mat, fmpq_mat, fmpz_mpoly_ctx, fmpz_poly
from flint import fmpq_poly, nmod_poly
from sympy import primerange
import networkx as nx

base = (
    Path(__file__).resolve().parents[2] / "explore/circuit-general/twistor-completion"
)
K = json.loads((base / "kernels.json").read_bytes())
T = fmpz_mpoly_ctx.get(("x", "y", "z"))
X = T.gens()


@cache
def powers(m):
    return [(m - i - j, i, j) for i in range(m + 1) for j in range(m + 1 - i)]


def pencil(arr):
    n = len(arr[0])
    P = [[sum(a * b for a, b in zip(X, row)) for row in E] for E in arr]

    @cache
    def det(rows):
        D = T.constant(0)
        for p in permutations(range(n)):
            neg = sum(p[i] > p[j] for i, j in combinations(range(n), 2))
            D += (-1) ** neg * prod(P[r][p[k]] for k, r in enumerate(rows))
        v = D.to_dict()
        return [int(v.get(e, 0)) for e in powers(n)]

    def minors(E):
        return [det(c) for c in combinations(E, n)]

    return minors


def symbolic(cols, E, prime, value):
    n = len(cols[0])
    D = pencil(cols)(E)
    M = fmpz_mat(D)
    assert M.rank() == len(D) == len(powers(n))
    Z = fmpz_mat([[a**i * b**j for _, i, j in powers(n)] for _, a, b in powers(n)])
    assert int(M.det() * Z.det()) % prime == value != 0
    return int(M.det()) % prime


def defects(r, D):
    n = r + 1
    E = powers(n)
    active = [j for j, exp in enumerate(E) if exp[0] == 0]
    small = [j for j, exp in enumerate(E) if exp[0]]
    low = [E[j][1:] for j in small]
    degree = len(low)
    A = fmpz_mat([[v[j] for j in active] for v in D])
    B = fmpz_mat([[-v[j] for j in small] for v in D])
    assert A.det()
    relation = A.solve(B)
    assert A * relation == B
    high = [E[j][1:] for j in active]

    def multiply(a, b):
        mat = []
        for i, j in low:
            t = (i + a, j + b)
            if t in high:
                mat.append(relation.tolist()[high.index(t)])
            else:
                mat.append([int(k == t) for k in low])
        return fmpq_mat(mat)

    U = multiply(1, 0)
    V = multiply(0, 1)
    assert U * V == V * U
    u = U.charpoly()
    assert u.degree() == degree
    Q = lcm(*(int(v.q) for v in u))
    coefficients = [int(c * Q) for c in u]
    assert gcd(*coefficients) == 1
    p = fmpz_poly(coefficients)
    _, factor = p.factor()
    degrees = sorted(f.degree() for f, k in factor)
    assert all(k == 1 for _, k in factor)
    # Express V as a polynomial in U by the cyclic vector at the constant monomial.
    z = fmpq_mat([[int(j == (0, 0)) for j in low]])
    powers0 = []
    for _ in range(degree):
        powers0.append(z.tolist()[0])
        z = z * U
    C = fmpq_mat(powers0)
    G = C.transpose().solve((fmpq_mat([powers0[0]]) * V).transpose())
    g = fmpq_poly(G.entries())
    assert g.degree() < degree
    # Exact common-zero witness for every root of u.
    Y = fmpq_poly([0, 1])
    for v in D:
        ev = sum((c * Y**a * g**b for c, (_, a, b) in zip(v, E)), fmpq_poly([]))
        assert not ev % u

    def coefficients0(f):
        D = lcm(*(int(c.q) for c in f))
        return dict(numerator=[str(int(c * D)) for c in f], denominator=str(D))

    # Verify irreducibility by possible factor degrees modulo good primes.
    def confirm(f):
        n = f.degree()
        possible = set(range(1, n // 2 + 1))
        checks = []
        cycle = transposition = False
        for q in primerange(2, 10000):
            r = nmod_poly([int(c) % q for c in f], q)
            if r.degree() != n:
                continue
            fact = r.factor()[1]
            if any(k != 1 for _, k in fact):
                continue
            widths = sorted(g.degree() for g, _ in fact)
            partial = {0}
            for k in widths:
                partial |= {j + k for j in partial}
            long_cycle = widths == [1, n - 1]
            one_even = [v for v in widths if not v % 2] == [2]
            if (
                not possible <= partial
                or (long_cycle and not cycle)
                or (one_even and not transposition)
            ):
                checks.append((q, widths))
                possible &= partial
            cycle |= long_cycle
            transposition |= one_even
            if not possible and cycle and transposition:
                return checks
        raise ArithmeticError("more primes required")

    return dict(
        degree=degree,
        degrees=degrees,
        polynomial=list(map(str, coefficients)),
        z=coefficients0(g),
        factors=[
            dict(coefficients=list(map(str, f)), checks=confirm(f))
            for f, _ in sorted(factor, key=lambda t: t[0].degree())
        ],
    )


def check(row, w):
    i = row["index"]
    r = w["level"]
    assert i == w["index"] and set(w["rational"]) <= set(w["first"]) <= set(
        w["padding"]
    )
    g = nx.Graph()
    g.add_nodes_from(range(12))
    g.add_edges_from(
        e for j, e in enumerate(K[i]["original_edges"]) if j not in w["padding"]
    )
    A = fmpz_mat(
        [
            [sum(K[i]["full_balanced_sources"][v][j] for v in S) for j in range(3)]
            for S in nx.connected_components(g)
        ]
    )
    assert A.rank() == 3 and A.nrows() == 4

    def common(Q):
        d = lcm(*(v.denominator for v in Q))
        return [int(v * d) for v in Q]

    x = common(list(map(Fraction, row["bare"][: r + 1])))
    j = next(j for j, v in enumerate(x) if v)
    data = common(
        [
            Fraction(c)
            for edge in row["all_currents"]
            for comp in edge
            for c in comp[: r + 1]
        ]
    )
    allrows = [data[z : z + r + 1] for z in range(0, len(data), r + 1)]
    ranks = [fmpz_mat(allrows[3 * t : 3 * t + 3]).rank() for t in range(16)]
    assert ranks == w["edge_ranks"] == [min(r + 1, 3)] * 16
    pairs = [
        list((a, b))
        for a, b in combinations(range(16), 2)
        if fmpz_mat(allrows[3 * a : 3 * a + 3] + allrows[3 * b : 3 * b + 3]).rank()
        < r + 1
    ]
    assert pairs == w["deficient_pairs"] == []
    M = [list(zip(*allrows[3 * u : 3 * u + 3])) for u in range(16)]
    C = [
        [
            [x[j] * v - x[a] * u for u, v in zip(edge[j], edge[a])]
            for a in range(r + 1)
            if a != j
        ]
        for edge in M
    ]
    top = symbolic(M, w["first"], w["prime"], w["first_det"])
    cycle = symbolic(C, w["cycle"], w["prime"], w["cycle_det"])
    p = w["rational_prime"]
    D = []
    for v in pencil(M)(w["rational"]):
        d = gcd(*v)
        D.append([u // d for u in v])
    points = 0
    for a in range(p + 1):
        for b in range(p if a < p else p + 1):
            pos = (1, a, b) if a < p else (0, 1, b) if b < p else (0, 0, 1)
            mon = [
                prod(pow(k, l, p) for k, l in zip(pos, exp)) % p
                for exp in powers(r + 1)
            ]
            assert any(sum(j * k for j, k in zip(c, mon)) % p for c in D)
            points += 1
    assert points == p * p + p + 1
    result = dict(index=i, points=points, first=top, cycle=cycle, **defects(r, D))
    if i == 435:
        S = (0, 1, 4, 7, 10)
        assert set(S) <= set(w["first"])
        result["alternate"] = dict(edges=S, **defects(r, pencil(M)(S)))
        assert result["alternate"]["degrees"] == [10]
    assert result["degrees"] == {1: [3], 2: [6], 3: [4, 6]}[r]
    return result


if __name__ == "__main__":
    rows = json.loads((base / "first/wheels.json").read_bytes())
    ranks = json.loads((base / "first/wheel_rank.json").read_bytes())
    assert [v["index"] for v in rows] == [244, 250, 259, 263, 435, 536, 547, 551]
    print(
        json.dumps(
            [check(row, w) for row, w in zip(rows, ranks, strict=True)], indent=1
        )
    )
