"""Local mixed-source tests, forest support and a transfer across a three-edge path."""

from itertools import combinations, product
from math import prod
from flint import fmpz_mat as Z
from collections import defaultdict
from pathlib import Path
from hashlib import sha256
import json
import runpy
from flint import fmpq as Q, fmpq_mat as Matrix
import verify

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "fiveloop" / "source_rank"


def digest(rows):
    return sha256(
        json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def rank(rows):
    return Matrix(rows).rank() if rows else 0


def obstruction(B, C, A, H, T):
    E = C.ncols()
    n = C.nrows()
    k = A.ncols()
    S = [e for e in range(E) if e not in T]
    bs = [B[e] for e in S]
    d = k + rank(bs) - rank(bs + A.transpose().tolist())
    ct = [C.transpose().tolist()[e] for e in T]
    rho = rank(ct)
    h = len(T) - rank([B[e] for e in T])
    R = rank([[x[i] * x[j] for i in range(n) for j in range(i + 1)] for x in ct])
    l = rho - h
    r = min(d, l)
    cap = (H - d) * rho + min(R, r * rho - r * (r - 1) // 2)
    return dict(T=T, d=d, rho=rho, h=h, R=R, blocked=max(h * (d - l), len(T) - cap, 0))


def first(edges, C, A, H):
    B = verify.incidence(edges).tolist()
    for m in range(1, len(edges)):
        for T in combinations(range(len(edges)), m):
            result = obstruction(B, C, A, H, T)
            if result["blocked"]:
                return result
    raise ArithmeticError("No proper subset found")


def historical():
    archive = {
        (r["family"], r["index"]): r
        for line in (SOURCE / "density_certificates.jsonl").read_text().splitlines()
        if (r := json.loads(line))
    }
    rows = runpy.run_path(str(SOURCE / "check.py"))["input_cases"]()
    table = []
    direct = []
    for family, j, g, sources in rows:
        old = archive[(family, j)]
        A = Matrix(sources)
        if old["density_status"] == "zero":
            result = first(g.edges, Matrix(g.cycle_matrix()), A, A.ncols())
            table.append([family, j, result])
        else:
            B = verify.incidence(g.edges)
            F = B * (B.transpose() * B).inv() * A
            D, U, _ = verify.solve(g.edges, list(map(Q, old["times"])), F.tolist())
            assert D and D == Q(old["density"])
            direct.append([family, j, str(D)])
    assert len(table) == 25 and len(direct) == 600
    return dict(
        obstructions=table, positive=len(direct), positive_sha256=digest(direct)
    )


def path_transfer(m, H):
    if H == 2:
        E, F = verify.path(m)
        p, q = E[0]
    else:
        E, F, I = verify.ladder(m)
        p, q = E[m][0], E[2 * m][0]
        assert E[m][1] == E[2 * m][1] and (p, q) not in E and (q, p) not in E
        t = [Q(1)] * len(E)
        for h in range(4, H + 1):
            E, F, t, I = verify.lift(E, F, t, I, h)
        F = [[b - c, c, a, *rest] for a, b, c, *rest in F]
    t = [Q(1 + (17 * j + j * j + 3 * m) % 13) for j in range(len(E))]
    B = verify.incidence(E)
    A = B.transpose() * Matrix(F)
    n = B.ncols()
    assert all(A[j, 0] == int(j == p) - int(j == q) for j in range(n))
    L = B.transpose() * Matrix([[u / x for u in row] for row, x in zip(B.tolist(), t)])
    a = Matrix([[x[0]] for x in A.tolist()])
    R = (a.transpose() * L.inv() * a)[0, 0]
    D, U, Y = verify.solve(E, t, F)
    assert D
    # Retain the old grounded vertex last.
    perm = lambda v: v + (H - 1 if v == n else 0)
    nodes = [perm(p), *range(n, n + H - 1), perm(q)]
    G = [(perm(a), perm(b)) for a, b in E] + list(zip(nodes, nodes[1:]))
    extra = [Q(1 + j) for j in range(H)]
    r = sum(extra)
    x = R / (R + r)
    tall = t + extra
    C, _, _ = verify.metric(G, tall, [[0] * H for _ in G])
    b = verify.incidence(G)
    table = []
    for d in range(2, H + 1):
        for s in [0, -2, 1]:
            Fs = [
                [u * (s if 1 <= j < d else 1) for j, u in enumerate(row)] for row in F
            ]
            Fs += [[int(j > 0 and i == j) for j in range(H)] for i in range(H)]
            determinant, V, Z0 = verify.solve(G, tall, Fs)
            assert V == U * (R + r)
            assert all(Z0[j, 0] == (1 - x) * Y[j, 0] for j in range(len(E)))
            assert all(Z0[j, 0] == x for j in range(len(E), len(G)))
            signed = (-1) ** (m * H * (H - 1) // 2) * s ** (m * (d - 1))
            assert determinant == D * signed * x * (1 - x) ** m / (R + r) ** H
            delta = (m + 1) * H - verify.volume(C, Z0).rank()
            assert delta == (0 if s else m * (d - 1))
            A = b.transpose() * Matrix(Fs)
            assert A.rank() == H
            case = obstruction(b.tolist(), C, A, H, tuple(range(len(E))))
            assert (
                case["d"] == (1 if s else d) and case["h"] == m and case["rho"] == m + 1
            )
            assert case["blocked"] == delta
            table.append([m, H, d, s, str(R), str(determinant), delta])
    return table


def forests(B, A, k, d):
    V = B.ncols()
    for chosen in combinations(range(B.nrows()), d):
        M = Z([B.tolist()[e] for e in chosen] + A.transpose().tolist())
        if M.det():
            assert M.nrows() == V
            yield chosen


def support(n, H, k):
    edges, F, _ = verify.ladder(n) if H == 3 else (*verify.path(n), None)
    B = Z([list(map(int, x)) for x in verify.incidence(edges).tolist()])
    C, _, _ = verify.metric(edges, [Q(1)] * len(edges), F)
    C = Z([list(map(int, x)) for x in C.tolist()])
    V = B.ncols()
    N = len(edges)
    A = B.transpose() * Z(F)
    if H == 3:
        A = Z([[v[1], v[2], v[0]] for v in A.tolist()])
    P = Z([row[:k] for row in A.tolist()])
    # Unprescribed potentials from unit conductances.
    X = (B.transpose() * B).inv() * A
    Y = B * X
    free = [
        [C[r, e] * Y[e, j] for e in range(1, N)] for j in range(k, H) for r in range(n)
    ]
    inv_det = int((B.transpose() * B).det())
    free = [[int(x * inv_det) for x in row] for row in free]
    d = V - k
    allowed = list(forests(B, P, k, d))
    pencils = {
        t: [[sum(B[e, i] * B[e, j] for e in t) for j in range(V)] for i in range(V)]
        for t in allowed
    }
    Arows = [
        [int(s == r) * P[i, j] for s in range(n) for i in range(V)]
        for j in range(k)
        for r in range(n)
    ]
    bottom = [[-z for z in row] + [0] * (N - 1) for row in Arows] + [
        [0] * (n * V) + row for row in free
    ]
    top = {r: {} for r in range(n)}
    for r, t in product(range(n), allowed):
        top[r][t] = [
            [0] * (r * V)
            + pencils[t][i]
            + [0] * ((n - r - 1) * V)
            + [C[r, e] * B[e, i] for e in range(1, N)]
            for i in range(V)
        ]
    poly = defaultdict(int)
    for groups in product(allowed, repeat=n):
        coeff = int(
            Z(sum((top[r][g] for r, g in enumerate(groups)), []) + bottom).det()
        )
        if coeff:
            exponent = tuple(sum(j in t for t in groups) for j in range(N))
            poly[exponent] += coeff
    data = sorted((x, v) for x, v in poly.items() if v)
    assert data
    for trial in range(3):
        c = [1 + trial * a for a in range(1, N + 1)]
        L = B.transpose() * Z([[x * z for x in row] for row, z in zip(B.tolist(), c)])
        Z0 = B * L.inv() * P
        fixed = [
            [C[r, e] * Z0[e, j] for e in range(1, N)]
            for j in range(k)
            for r in range(n)
        ]
        expected = Matrix(fixed + free).det() * L.det() ** n
        actual = sum(v * prod(c[j] ** a for j, a in enumerate(z)) for z, v in data)
        assert expected == actual
    count = [0, 0, 0]
    for m in range(1, N):
        for S in combinations(range(N), m):
            s = rank([B.tolist()[i] for i in S])
            rho = rank([C.transpose().tolist()[i] for i in S])
            a = rank([B.tolist()[i] for i in S] + P.transpose().tolist()) - k
            left = n * a
            right = n * s - max(0, m - (H - k) * rho)
            degree = max(sum(z[i] for i in S) for z, v in data)
            assert degree <= min(left, right)
            count[0] += left < right
            count[1] += left > right
            count[2] += degree == min(left, right)
    return dict(
        n=n,
        H=H,
        k=k,
        forests=len(allowed),
        coefficients=len(data),
        sha256=digest(data),
        subset_counts=count,
    )


def main():
    ladders = [
        row for m in range(2, 11) for H in range(2, 6) for row in path_transfer(m, H)
    ]
    polys = [support(2, 3, k) for k in range(1, 4)] + [support(3, 2, 2)]
    return dict(
        controls=dict(
            rows=len(ladders),
            sha256=digest(ladders),
            examples=[row for row in ladders if row[0] == 6 and row[1] == 3],
        ),
        polynomials=polys,
        historical=historical(),
    )


if __name__ == "__main__":
    print(json.dumps(main(), sort_keys=True, indent=1))
