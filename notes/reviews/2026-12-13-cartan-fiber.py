"""Independent response charts by grounded voltages and effective-current derivatives."""

from itertools import product
from math import prod
from pathlib import Path
from flint import fmpq as Q, fmpq_mat
import sympy as sp
import json

here = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six"


def incidence(nodes, edges):
    return fmpq_mat([[int(i == a) - int(i == b) for a, b in edges] for i in nodes[:-1]])


def pairs(v):
    return [(i, v[-1]) for i in v[:-1]]


def network(edges, terms, other=None):
    nodes = sorted(set(sum(edges, ())))
    M = incidence(nodes, edges)
    P = incidence(nodes, pairs(terms) + (pairs(other) if other else []))

    def solve(t):
        L = M * fmpq_mat(
            [
                [x / w for x in row]
                for w, row in zip(t, M.transpose().tolist(), strict=True)
            ]
        )
        V = L.solve(P)
        G = P.transpose() * V
        return G, L.det() * prod(t), M.transpose() * V

    return solve


def triple(M):
    return [M[0, 0] - M[0, 1], M[1, 1] - M[0, 1], M[0, 1]]


def charts(E, tri, s, mid):
    exterior = [e for e in E if not set(e) & set(tri)]
    terms = sorted(
        i for i in set(sum(exterior, ())) if sum(i in e for e in exterior) == 2
    )
    U = sorted(i for e in exterior if s in e for i in e if i != s)
    assert len(U) == 3 and mid in U and mid not in terms
    star = [tuple(sorted((s, i))) for i in U]
    R = [e for e in exterior if s not in e]
    H0 = network(R, terms, U)
    full = network(R + star, terms)
    base = [Q(E.index(e) + 1) for e in R + star]
    H, V, _ = full(base)

    def solve(t):
        G, r, _ = H0(t)

        def block(i, j):
            return fmpq_mat([[G[a + i, b + j] for b in range(2)] for a in range(2)])

        D = block(0, 0) - H
        L = block(0, 2)
        N = block(2, 2)
        alpha, beta = r * D.det(), r * L.det()
        inv = fmpq_mat([[D[1, 1], -D[0, 1]], [-D[1, 0], D[0, 0]]])
        delta = triple(L.transpose() * inv * L * r - N * alpha)
        return [alpha, beta, *delta]

    def check(t):
        a, b, *d = solve(t)
        assert a > 0 and b and min(d) > 0
        y = [z / a for z in d]
        G, r, I = full(t + y)
        assert H == G and r == b * b / a
        J = fmpq_mat(
            [
                triple(fmpq_mat([[u * u, u * v], [u * v, v * v]]) / (length * length))
                for (u, v), length in zip(I.tolist()[-3:], y)
            ]
        )
        assert abs(J.det()) == abs(a / b) ** 3
        return y, r

    return solve, check, triple(H), V, base, R, U


def genus(coef):
    y, z, a, b = sp.symbols("y z A B")
    alpha, beta, *d = [
        sum(sp.Rational(str(u)) * v for u, v in zip(row, [1, y, z, y * z]))
        for row in coef
    ]
    inv = sp.solve([alpha - a, beta - b], [y, z])
    assert y in inv and z in inv
    polys = [sp.expand(t.subs(inv)) for t in d]
    assert sum(sp.degree(t, b) == 2 for t in polys) == 1
    q = next(t for t in polys if sp.degree(t, b) == 2)
    D = sp.factor(sp.discriminant(q, b))
    assert D != 0 and sp.degree(D, a) <= 2
    return str(D), int(
        any(
            n % 2
            for g, n in sp.factor_list(D, a)[1]
            if g.as_poly(a).monic().as_expr() != a
        )
    )


def boxcheck(coeff, box):
    a, b = map(Q, [box["alpha"], box["beta"]])
    eps = Q(box["epsilon"])
    A, B, *arms = coeff
    det = A[1] * B[2] - B[1] * A[2]
    assert abs(det) == Q(box["jacobian"])
    assert 2 * eps * eps / (abs(det * b) * (1 + eps)) == Q(box["control"])

    def point(i, j):
        x = a * (1 + Q(i, 2) * (2 * eps + eps * eps)) - A[0]
        w = b * (1 + Q(j, 2) * eps) - B[0]
        y, z = (x * B[2] - w * A[2]) / det, (w * A[1] - x * B[1]) / det
        return [y, z] + [c + d * y + e * z + f * y * z for c, d, e, f in arms]

    def transform(row):
        a, b, c = row
        return [a, 2 * b - (a + c) / 2, c]

    values = [point(i, j) for i, j in product(range(3), repeat=2)]
    lower = []
    for v in zip(*values):
        rows = [transform(v[j : j + 3]) for j in (0, 3, 6)]
        lower.append(min(min(transform(col)) for col in zip(*rows)))
    assert min(lower) > 0
    return str(min(lower))


def verify(E, record):
    s, m, _ = record["chosen"]
    solve, check, H, V, base, R, U = charts(E, record["triangle"], s, m)
    assert list(map(str, H)) == record["metric"] and str(V) == record["determinant"]
    assert check(base[:6]) == (base[6:], V)
    i, j = [R.index(E[k]) for k in record["lengths"]]

    def sample(x, y):
        t = base[:6]
        t[i], t[j] = x, y
        return solve(t)

    vals = [sample(Q(i), Q(j)) for i, j in product([1, 2], repeat=2)]
    coeff = [
        [
            4 * a - 2 * b - 2 * c + d,
            -2 * a + b + 2 * c - d,
            -2 * a + 2 * b + c - d,
            a - b - c + d,
        ]
        for a, b, c, d in zip(*vals)
    ]
    assert [[str(t) for t in row] for row in coeff] == record["coefficients"]
    assert [k for k, row in zip(U, coeff[2:]) if row[-1]] == [m]
    for x, y in product([1, 2, 3], [1, 2, 3]):
        t = base[:6]
        t[i] += Q(x, 173)
        t[j] += Q(y, 227)
        check(t)
    # All 64 coefficients of all five multiaffine polynomials.
    data = {}
    for flags in product([0, 1], repeat=6):
        data[flags] = solve([Q(1 + i) for i in flags])
    for k in range(6):
        for v in sorted(data):
            if v[k]:
                continue
            u = v[:k] + (1,) + v[k + 1 :]
            L, R0 = data[v], data[u]
            data[v] = [2 * a - b for a, b in zip(L, R0)]
            data[u] = [b - a for a, b in zip(L, R0)]
    assert sum(bool(row[1]) for row in data.values()) == record["beta_terms"]
    assert all(sum(k) == 3 for k, row in data.items() if row[1])
    assert all(
        not row[0] and not row[1] and all(not w for u, w in zip(U, row[2:]) if u != m)
        for k, row in data.items()
        if k[i] and k[j]
    )
    assert all(not k[i] for k, row in data.items() if row[1]) == record["independent"]
    D, g = genus(coeff)
    direct = any(set(R[j]) <= set(U) for j in [i, j])
    assert g == 1 - direct
    return dict(
        tree=str(V),
        beta=record["beta_terms"],
        direct=direct,
        box_floor=boxcheck(coeff, record["box"]),
        discriminant=D,
        genus=g,
    )


def main():
    E = json.loads((here / "census/receipt_10.json").read_text())["census"]["core_rows"]
    raw = json.loads((here / "cartan/fiber.json").read_text())["cores"]
    tests = {k: verify(list(map(tuple, E[int(k)]["edges"])), r) for k, r in raw.items()}
    return dict(
        charts=10 * len(tests), coefficients=5 * 64 * len(tests), controls=tests
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
