"""Conjugate conics and lines as sharp simultaneous original current mixtures."""

from flint import (
    fmpq as Q,
    fmpq_mat as M,
    nmod_mat as N,
    fmpz_mod_poly_ctx,
    fq_default_ctx,
)
from itertools import combinations, product
import networkx as nx
from math import prod
import json
from hashlib import sha256
from one_square import chart, g, m
from z5_general import terms, minors
from z5_end_square import indices

cases = (76, 90, 95, 96, 127, 144) + indices


def reduce(x, p):
    return int(x.p) * pow(int(x.q), -1, p) % p


def entries(X, p):
    return N([[reduce(v, p) for v in r] for r in X.tolist()], p)


def basis(i):
    doc, S, f, h, _ = chart(i, [])
    K = g.vector(doc["bare"])
    assert K[0]
    L = M(
        [
            [int(v == 8 + j) - int(w == 8 + j) for v, w in m.base.DATA[i]["edges"]]
            for j in range(3)
        ]
    )
    raw = [M([g.vector(v) for v in e]) for e in doc["currents"]]
    # Normalized constants at the source vertices.
    assert L * M([list(v.entries()) for v in raw]) == M(
        [[x * int(t == j) for t in range(3) for x in K] for j in range(3)]
    )
    A = []
    V = []
    T = []
    for j, W in enumerate(raw):
        ell = [a[0] / K[0] for a in W.tolist()]
        t = [a[k] - v * K[k] for a, v in zip(W.tolist(), ell) for k in range(1, 5)]
        T.append(t + ell)
        if j in S:
            a = g.primitive(t)
            fac = next(u / v for u, v in zip(a, t) if v)
            assert all(u == fac * v for u, v in zip(a, t))
            A.append(a)
            V.append(
                [
                    (int(k == j) - x) * fac
                    for k, x in enumerate((M([ell]) * L).entries())
                ]
            )
    assert tuple(sorted(S)) == tuple(S)
    T = M(T)
    R = M(V + L.tolist())
    D = M(
        [r + [0] * 3 for r in A]
        + [[0] * 12 + [int(j == k) for k in range(3)] for j in range(3)]
    )
    assert T.rank() == 8 and R * T == D
    # Coordinates of all original rows in this eight-dimensional basis.
    J = next(
        J
        for J in combinations(range(15), 8)
        if M([[r[j] for j in J] for r in D.tolist()]).det()
    )
    C = (
        M([[r[j] for j in J] for r in T.tolist()])
        * M([[r[j] for j in J] for r in D.tolist()]).inv()
    )
    assert C * D == T
    B = minors(A, 4, 4)
    return A, B, C, R, f, h


def kernel(rows):
    # One-dimensional null space over an extension field.
    A = [r[:] for r in rows]
    piv = []
    for j in range(len(A[0])):
        k = len(piv)
        z = next((t for t in range(k, len(A)) if not A[t][j].is_zero()), None)
        if z is None:
            continue
        A[k], A[z] = A[z], A[k]
        t = A[k][j] ** -1
        A[k] = [t * x for x in A[k]]
        for l in range(len(A)):
            if l != k:
                A[l] = [x - A[l][j] * y for x, y in zip(A[l], A[k])]
        piv.append(j)
    if len(piv) != len(A):
        return
    j = next(t for t in range(len(A[0])) if t not in piv)
    ans = [-r[j] for r in A]
    ans.insert(j, A[0][piv[0]])
    return ans


def multiply(U, V, d, k):
    w = [U[0] * 0 for _ in terms(d + k)]
    for x, s in zip(U, terms(d)):
        for y, t in zip(V, terms(k)):
            w[terms(d + k).index(tuple(a + b for a, b in zip(s, t)))] += x * y
    return w


def solve(X, r, p):
    B = N([list(v) + [y] for v, y in zip(zip(*X), r)], p)
    A, k = B.rref()
    vals = [0] * len(X)
    for h in range(k):
        j = next(j for j in range(len(X) + 1) if A[h, j])
        if j == len(X):
            return
        vals[j] = int(A[h, len(X)])
    assert N([vals], p) * N(X, p) == N([r], p)
    return vals


def quartic(U, p):
    # Exhaust all projective classes by their first nonzero coordinate.
    values = []
    for j in range(3):
        for suffix in product(range(p), repeat=2 - j):
            r = (0,) * j + (1,) + suffix
            w = (
                sum(x * prod(a**b for a, b in zip(r, t)) for x, t in zip(U, terms(4)))
                % p
            )
            if not w:
                return
            values.append(w)
    assert len(values) == p * p + p + 1
    return m.digest(values)


def odd(form, p):
    """Test the two conics by a binary resultant over the prime field."""
    A = N([[x**j for j in range(5)] for x in range(5)], p).inv()
    for cycle in range(3):
        for k in range(min(p, 9)):
            aa, ab, ac, bb, bc, cc = form
            a = aa * k * k - ab * k + bb
            if a.is_zero():
                continue

            def value(x, z):
                b = (ab - 2 * k * aa) * x + (bc - k * ac) * z
                c = aa * x * x + ac * x * z + cc * z * z
                d, e, f = a**p, b**p, c**p
                return int((a * f - c * d) ** 2 - (a * e - b * d) * (b * f - c * e))

            R = list(map(int, (A * N([[value(x, 1)] for x in range(5)], p)).entries()))
            assert R[4] == value(1, 0)
            if R[4] and all(
                sum(c * x**j for j, c in enumerate(R)) % p for x in range(p)
            ):
                return dict(cycle=cycle, k=k, resultant=R)
        form = [form[j] for j in (3, 4, 1, 5, 2, 0)]


def quintic(B):
    X = []
    for i in range(5):
        for j in range(3):
            X.append(
                multiply(B[4 - i], [(-1) ** i * int(j == k) for k in range(3)], 4, 1)
            )
    return X


def local(data, p, count):
    A, B, C, R, f, h = data
    try:
        Z = entries(R, p)
        E = fmpz_mod_poly_ctx(p)([reduce(v, p) for v in f])
        if E.degree() != 10 or not E.is_irreducible():
            return
        U = [reduce(v, p) for v in h]
    except ValueError:
        return
    field = fq_default_ctx(modulus=E.monic(), var="a")
    t = field.gen()
    y = sum(x * t**j for j, x in enumerate(U))
    if count == 4:
        form = kernel(
            [
                [a * a, a, a * c, field(1), c, c * c]
                for a, c in (
                    (t ** (p ** (2 * j)), y ** (p ** (2 * j))) for j in range(5)
                )
            ]
        )
        if form is None:
            return
        assert [z ** (p * p) for z in form] == form
        v = [int(x) for x in multiply(form, [z**p for z in form], 2, 2)]
        witness = odd(form, p)
        if not witness:
            return
        witness["digest"] = quartic(v, p)
        assert witness["digest"]
        c = solve(B, v, p)
        if not c:
            return
        k = [(-1) ** j * c[4 - j] % p for j in range(5)]
        u = next(j for j, z in enumerate(k) if z)
        W = [
            [k[u] * int(l == j) - k[j] * int(l == u) for l in range(5)] + [0] * 3
            for j in range(5)
            if j != u
        ]
        assert N(W, p).rank() == 4 and not any(
            (N(W, p) * N([[x] for x in k + [0] * 3], p)).entries()
        )
    else:
        form = kernel([[t, field(1), y], [t ** (p**5), field(1), y ** (p**5)]])
        assert form and [z ** (p**5) for z in form] == form
        lines = [[z ** (p**j) for z in form] for j in range(5)]
        witness = next(
            (
                I
                for I in combinations(range(5), 3)
                if not m.cofactor([lines[i] for i in I]).is_zero()
            ),
            None,
        )
        if not witness:
            return
        v = [field(1)]
        for j, line in enumerate(lines):
            v = multiply(v, line, j, 1)
        v = list(map(int, v))
        c = solve(quintic(B), v, p)
        if not c:
            return
        W = [[int(j == l) for l in range(5)] + c[3 * j : 3 * j + 3] for j in range(5)]
    X = N(W, p) * Z
    return dict(prime=p, count=count, coefficients=c, polynomial=v, witness=witness), X


def recover(data, W, p, record):
    # Check the final integer matrix directly on a triangular interpolation grid.
    n = record["count"]
    A, B, C, R, f, h = data
    values = N(W[:n], p) * entries(C, p)
    if n == 5:
        assert N([row[:5] for row in values.tolist()], p).det()
    reference = record["polynomial"]
    ratio = None
    for i in range(n + 1):
        for j in range(n + 1 - i):
            charge = (1, i, j)
            Z = evaluation(A, charge, p)
            v = N([list(r) for r in (values * Z).tolist()], p)
            v = N([row[:n] for row in v.tolist()], p)
            t = int(v.det())
            b = (
                sum(
                    q * prod(x**e for x, e in zip(charge, k))
                    for q, k in zip(reference, terms(n))
                )
                % p
            )
            if b and ratio is None:
                ratio = (t * pow(b, -1, p)) % p
            assert (t - ratio * b) % p == 0 if ratio is not None else not t
    assert ratio
    return ratio


def evaluation(A, v, p):
    return N(
        [
            [sum(x * t[4 * j + k] for j, x in enumerate(v)) for k in range(4)] + [0]
            for t in A
        ]
        + [[0] * 4 + [x] for x in v],
        p,
    )


def rank_tests(data, W):
    A, B, C, R, f, h = data
    for p in g.sp.primerange(1009, 2000):
        try:
            T = N(W, p) * entries(C, p)
        except ValueError:
            continue
        if not T.det():
            continue
        D = T.tolist()[:7]
        k = [
            (-1) ** i * int(N([r[:i] + r[i + 1 :] for r in D], p).det()) % p
            for i in range(8)
        ]
        assert not any((N(D, p) * N([[x] for x in k], p)).entries())
        z = k[5:]
        if not any(z):
            continue
        det = N(
            [r[:4] + [u] for r, u in zip(evaluation(A, z, p).tolist()[:5], k[:5])], p
        ).det()
        if det:
            return dict(prime=p, normal=k, transverse=int(det), full=int(T.det()))
    raise AssertionError("rank")


def lift(rows):
    # Only the first four or five rows have prescribed residues.
    M = prod(p for p, X in rows)
    out = [[0] * 16 for _ in range(8)]
    for p, X in rows:
        c = M // p
        c *= pow(c, -1, p)
        for i, t in enumerate(X.tolist()):
            for j, z in enumerate(t):
                out[i][j] += int(z) * c
    for i in range(5):
        out[i] = [(x + M // 2) % M - M // 2 for x in out[i]]
    for i in range(5, 8):
        out[i] = [int(v) - 128 for v in sha256(bytes([i])).digest()[:16]]
    return out


def paths(i):
    edges = list(map(tuple, m.base.DATA[i]["edges"]))
    G = nx.Graph(edges)
    assert len(edges) == 16 and nx.is_connected(G) and len(G) == 12
    records = []
    for v in range(8, 12):
        H = G.copy()
        H.remove_node(v)
        assert nx.is_connected(H)
        A = []
        witnesses = []
        for a, b in combinations(sorted(G[v]), 2):
            for path in sorted(nx.all_simple_paths(H, a, b)):
                L = [v] + path + [v]
                pairs = list(zip(L, L[1:]))
                u = [int((x, y) in pairs) - int((y, x) in pairs) for x, y in edges]
                if M(A + [u]).rank() > len(A):
                    A.append(u)
                    witnesses.append(path)
        assert len(A) == 5
        records.append(witnesses)
    return records


def run(ids):
    used = set()
    cert = []
    rows = []
    cache = []
    for i in ids:
        data = basis(i)
        cache.append(data)
        reports = []
        for n in (4, 5):
            for p in g.sp.primerange(11, 2000):
                if p in used:
                    continue
                v = local(data, p, n)
                if v:
                    used.add(p)
                    report, X = v
                    rows.append((p, X))
                    reports.append(report)
                    break
            else:
                raise AssertionError((i, n))
        cert.append(dict(index=i, local=reports, through_source=paths(i)))
    W = lift(rows)
    for data, proof in zip(cache, cert, strict=True):
        for rec in proof["local"]:
            rec["determinant_ratio"] = recover(data, W, rec["prime"], rec)
        proof["seven_eight"] = rank_tests(data, W)
    return dict(weights=W, graphs=cert)


if __name__ == "__main__":
    print(json.dumps(run(cases), indent=1))
