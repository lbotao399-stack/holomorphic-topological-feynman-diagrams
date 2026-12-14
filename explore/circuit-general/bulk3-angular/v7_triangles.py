"""First tensors and four integral linear combinations on the two triangles."""

from itertools import combinations
import json
from math import prod, isqrt, lcm
from pathlib import Path

from flint import nmod_mat as N, fmpq as Q, fmpq_mat as M, fmpz_mat as Z
from z5_general import primitive
from z5_triangles import deletion

HERE = Path(__file__).resolve().parent
INDEX = (69, 70, 71, 73, 74, 75, 178, 179, 180)
USE = (0, 1, 3, 5, 7, 10, 13, 15)


def geometry(row):
    # Trace the two bivalent subdivisions on one triangle and the
    # solitary subdivision on the other, keeping the link orientation.
    import networkx as nx

    G = nx.Graph()
    G.add_edges_from(row["edges"], marks=())
    for v in row["S0"]:
        x, y = G[v]
        assert x != y and not G.has_edge(x, y)
        G.add_edge(x, y, marks=G[x][v]["marks"] + (v,) + G[v][y]["marks"])
        G.remove_node(v)
    A, B = [set(t) for t in nx.enumerate_all_cliques(G) if len(t) == 3]
    assert not A & B
    (link,) = [{a, b} for a, b in G.edges if {a, b} & A and {a, b} & B]
    for S, T in [(A, B), (B, A)]:
        marked = [
            (set(e), G[e[0]][e[1]]["marks"])
            for e in G.subgraph(S).edges
            if G[e[0]][e[1]]["marks"]
        ]
        pair = [G[a][b]["marks"] for a, b in G.subgraph(T).edges]
        if (
            len(marked) == 1
            and len(marked[0][1]) == 1
            and sorted(map(len, pair)) == [0, 1, 2]
        ):
            assert len(link & S) == 1
            (v,) = marked[0][1]
            return dict(
                link=sorted(link),
                single=v,
                incident=bool(marked[0][0] & link),
                double_triangle=sorted(T),
            )


def matrix(index, info):
    data = json.loads((HERE / f"current_{index}.json").read_bytes())
    cols = ["1", "z3", "z5", "z3*z3", "z7"]

    def w(d):
        assert set(d) <= set(cols)
        return [Q(d.get(k, 0)) for k in cols]

    K = w(data["bare"])
    assert K[0] and not any(K[3:])
    rows = []
    hi = []
    for edge in data["currents"]:
        a = []
        for d in edge:
            v = w(d)
            b = v[0] / K[0]
            a.extend([b, v[1] - b * K[1], v[2] - b * K[2], v[3]])
            hi.append(v[3:])
        rows.append(a)
    assert M(hi).rank() == 1
    H = M([r[3::4] for r in rows])
    assert H.rank() == 1 and M(rows).rank() == 8
    mask = [j for j, v in enumerate(H.tolist()) if any(v)]
    first = mask[0]
    F = primitive(H.tolist()[first])
    assert F == [
        int(8 + t == info["single"]) if info["single"] < 11 else 1 for t in range(3)
    ] or [-x for x in F] == [
        int(8 + t == info["single"]) if info["single"] < 11 else 1 for t in range(3)
    ]
    if not info["incident"]:
        assert all(not w[-1] for w in hi)
    return rows, mask, F, data["checks"]["signs"].count(1)


def coordinates(rows, mask, F):
    low = [primitive([v for j, v in enumerate(r) if j % 4 in (1, 2)]) for r in rows]
    I = []
    for j in range(16):
        if j not in mask and Z([low[k] for k in I + [j]]).rank() > len(I):
            I.append(j)
    assert len(I) == 4
    R = M([low[k] for k in I])
    blocks = [[z[0::2], z[1::2]] for z in R.tolist()]
    # Coefficients for L A=(T;0), L B=(0;T).
    system = Z(
        [
            primitive(
                [
                    int(t == pos) * blocks[j][col][u]
                    - int(t == pos2) * blocks[j][1 - col][u]
                    for t in range(4)
                    for j in range(4)
                ]
            )
            for pos, col, pos2 in [
                (0, 1, -1),
                (3, 0, -1),
                (0, 0, 1),
                (1, 0, 2),
                (2, 0, 3),
            ]
            for u in range(3)
        ]
    )
    H, nullity = system.nullspace()
    assert nullity == 1
    L = M(4, 4, primitive([H[j, 0] for j in range(16)]))
    T = (L * R).tolist()
    assert L.det() and not any(T[3][0::2]) and not any(T[0][1::2])
    assert [z[0::2] for z in T[:-1]] == [z[1::2] for z in T[1:]]
    P = Z(3, 3, primitive([v for z in T[:-1] for v in z[0::2]]))
    x, y, z = primitive((M([F]) * M(P).inv()).entries())
    d = x * z - y * y
    assert d
    return I, P, d


def solve(rows, mask, P):
    # Work in the cubic ring t^3=g. Target columns are
    # t^2 q, q, t q, 0 for a quadratic q over the residue field.
    E = M([rows[i] for i in USE])
    J = []
    for j in range(12):
        if M([E.transpose().tolist()[i] for i in J + [j]]).rank() > len(J):
            J.append(j)
    assert len(J) == 8
    inv = M([E.transpose().tolist()[i] for i in J]).inv().transpose()

    B = [[int(j == 4 * i) for j in range(12)] for i in range(3)]
    for i in range(4):
        row = [0] * 12
        for j in range(3):
            if i < 3:
                row[4 * j + 1] = int(P[i, j])
            if i > 0:
                row[4 * j + 2] = int(P[i - 1, j])
        B.append(row)
    B.append(rows[mask[0]])
    D = M([[w[j] for j in J] for w in B]) * inv
    assert D * E == M(B)
    denominators = lcm(*(int(z.q) for z in D.entries() + D.inv().entries()))

    def trial(p, g):
        if denominators % p == 0:
            return
        target = [[0] * 12 for i in range(3)]
        for u in range(3):
            for i in range(3):
                for col, e in enumerate((2, 0, 1)):
                    target[(i + e) % 3][4 * u + col] += int(P[i, u]) * g ** (
                        (i + e) // 3
                    )
        target.append(rows[mask[0]])
        A = M([[w[j] for j in J] for w in target]) * inv
        assert A * E == M(target)
        if int(P.det()) % p == 0 or any(int(z.q) % p == 0 for z in A.entries()):
            return
        return [[int(v.p) * pow(int(v.q), -1, p) % p for v in w] for w in A.tolist()]

    return trial


def primes():
    for p in range(7, 500, 6):
        if all(p % a for a in range(2, isqrt(p) + 1)):
            g = next(t for t in range(2, p) if pow(t, (p - 1) // 3, p) != 1)
            yield p, g


def certificate(i, info, bank):
    rows, mask, F, n = matrix(i, info)
    I, P, d = coordinates(rows, mask, F)
    attempt = solve(rows, mask, P)
    for p, g in bank:
        value = attempt(p, g)
        if value:
            return value, dict(
                index=i,
                geometry=info,
                high=mask,
                source=F,
                positive=n,
                low_basis=I,
                determinant=d,
                prime=p,
                g=g,
            )
    raise ValueError(i)


p = 2147483629


def mod(z):
    return int(z.p) * pow(int(z.q), -1, p) % p


def complete(A, idx, info):
    blocks = []
    for i in idx:
        X, _, _, _ = matrix(i, info[i])
        blocks.append(N([[mod(w) for w in X[j]] for j in USE], p))
    for seed in range(12):
        extra = [
            [int(j == l) if not seed else (j + 1) ** (l + seed) for j in range(8)]
            for l in range(4)
        ]
        T = N([[a % p for a in r] for r in A + extra], p)
        if not T.det():
            continue
        determinants = []
        for U in blocks:
            H = (T * U).tolist()
            if (
                N(
                    [[int(a) for j, a in enumerate(row) if j % 4] for row in H[:5]], p
                ).rank()
                != 5
            ):
                break
            pivot = next(int(t) for t in H[3][3::4] if t)
            k = H[3][3::4].index(pivot) * 4 + 3
            L = []
            for n, row in enumerate(H[:6]):
                if n == 3:
                    continue
                Z = [
                    (int(a) * pivot - int(b) * int(row[k])) % p
                    for a, b in zip(row, H[3])
                ]
                assert not any(Z[3::4])
                L.append([v for j, v in enumerate(Z) if j % 4 != 3])
            V = []
            for i in range(4):
                for j in range(4 - i):
                    P = [
                        [(x + i * y + j * z) % p for x, y, z in zip(r, r[3:], r[6:])]
                        for r in L
                    ]
                    V.append([int(N(S, p).det()) for S in combinations(P, 3)])
            det = int(N(V, p).det())
            if not det:
                break
            determinants.append(det)
        else:
            return dict(
                rows=extra, prime=p, determinants=determinants, invertible=int(T.det())
            )
    raise ValueError(idx)


def main(indices=INDEX):
    D = json.loads((HERE.parent / "fiveloop/enum_d3.json").read_bytes())["bulk3"]
    rows = {r["index"]: r for r in D if r["core"] == "V8_1"}
    info = {i: a for i, r in rows.items() if (a := geometry(r))}
    assert len(rows) == 136 and tuple(info) == INDEX
    supports = [
        t
        for t in combinations(range(16), 8)
        if all(deletion(rows[i]["edges"], t) == (5, True) for i in INDEX)
    ]
    assert len(supports) == 95 and supports[0] == USE
    bank = primes()
    tests = [certificate(i, info[i], bank) for i in indices]
    modulus = prod(r["prime"] for _, r in tests)
    C = Z(4, 8)
    for R, r in tests:
        p = r["prime"]
        s = modulus // p
        C += Z(R) * (s * pow(s, -1, p))
    A = [
        [int(v + modulus // 2) % modulus - modulus // 2 for v in row]
        for row in C.tolist()
    ]
    for R, r in tests:
        assert [[v % r["prime"] for v in row] for row in A] == R
    return dict(
        tested=len(rows),
        supports=len(supports),
        indices=USE,
        rows=A,
        extensions=complete(A, indices, info),
        modulus=modulus,
        certificates=[r for _, r in tests],
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
