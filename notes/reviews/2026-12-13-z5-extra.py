"""Independent inverse charts, Euler pole tests and tree-flow recovery."""

from importlib import import_module
from itertools import combinations
from pathlib import Path
import json, sys
from flint import fmpq as Q, fmpq_mat as M

m = import_module("2026-12-13-z5-first")
from flint import fmpz_mat as Z, nmod_mat as N, nmod_poly as P
import sympy as sp

diff = import_module("2026-12-13-z5-differentiated")
sys.path.insert(0, str(m.base.BULK))
import z5_general as geom

CHANNELS = ("1", "z3", "z5", "z3*z3", "z7")
SLOTS = {
    144: (18, 19, 20, 33, 34, 35, 36, 37, 38, 42, 43, 44, 45, 46),
    95: (18, 19, 20, 21, 22, 23, 36, 37, 38, 42, 43, 44, 45, 46),
    76: (18, 19, 20, 21, 22, 23, 30, 31, 32, 39, 40, 41, 45, 46),
}


def trees(edges):
    # Seed the three flows by routing each source to 11 along a tree.
    for T in combinations(range(16), 11):
        G = [[] for _ in range(12)]
        for e in T:
            u, v = edges[e]
            G[u].append((v, e, 1))
            G[v].append((u, e, -1))
        order = [11]
        parent = {11: None}
        for v in order:
            for w, e, s in G[v]:
                if w not in parent:
                    parent[w] = (v, e, -s)
                    order.append(w)
        if len(order) != 12:
            continue
        F = [[0] * 3 for j in range(16)]
        for j in range(3):
            v = 8 + j
            while v != 11:
                v, e, s = parent[v]
                F[e][j] = s
        yield T, F


def vector(d):
    assert set(d) <= set(CHANNELS)
    return [Q(d.get(k, "0")) for k in CHANNELS]


def recover(i, d):
    edges = m.base.DATA[i]["edges"]
    tree_rows = list(trees(edges))
    T, F = tree_rows[0]
    # A complement to a tree seeds the five fundamental cycles.
    C = []
    for e, (a, b) in enumerate(edges):
        if e in T:
            continue
        root = {b: None}
        order = [b]
        for x in order:
            for f in T:
                if x not in edges[f]:
                    continue
                y = sum(edges[f]) - x
                if y not in root:
                    root[y] = (x, f, 1 if edges[f][0] == y else -1)
                    order.append(y)
        row = [0] * 16
        row[e] = 1
        while a != b:
            a, f, s = root[a]
            row[f] = -s
        C.append(row)
    for _, H in tree_rows:
        for j in range(3):
            assert all(
                H[e][j]
                == F[e][j]
                + sum(
                    H[l][j] * c[e]
                    for l, c in zip([k for k in range(16) if k not in T], C)
                )
                for e in range(16)
            )
    bare = next(
        r["channels"]
        for r in json.loads((m.base.BULK / "path_bare.json").read_bytes())["rows"]
        if r["index"] == i
    )
    assert bare == d["bare"]
    K = vector(bare)
    U = M(
        [
            [int(j == s) * c[e] for c in C for j in range(3)]
            for e in range(16)
            for s in range(3)
        ]
    )
    J = M([[F[e][s] * z for z in K] for e in range(16) for s in range(3)])
    A = U.tolist()
    B = J.tolist()
    a, b = edges[-1]
    L = [0] * 48
    L[45 + a - 8] = 1
    if b != 11:
        L[45 + b - 8] = -1
    rows = [A[s] for s in SLOTS[i]] + [(M([L]) * U).tolist()[0]]
    values = [vector(r["channels"]) for r in d["integrals"]] + [
        [Q(3, 8) * z for z in K]
    ]
    lower = [B[s] for s in SLOTS[i]] + [(M([L]) * J).tolist()[0]]
    answer = J + U * (M(rows).inv() * (M(values) - M(lower)))
    assert answer == M([vector(c) for v in d["currents"] for c in v])
    bounds = m.path.bounds()
    signs = []
    for row in answer.tolist():
        lo, hi = [
            sum(op(z * x for x in bounds[k]) for k, z in zip(CHANNELS, row))
            for op in [min, max]
        ]
        assert lo * hi > 0 or lo == hi == 0
        signs.append(1 if lo > 0 else -1 if hi < 0 else 0)
    assert signs == d["checks"]["signs"]
    return dict(
        trees=len(tree_rows),
        tree=T,
        det=int(M(rows).det()),
        signs=[signs.count(v) for v in [1, -1, 0]],
        rank=answer.rank(),
    )


def check(i, chart, planes):
    d = json.loads((m.base.BULK / f"current_{i}.json").read_bytes())
    assert d["index"] == i == chart["index"]
    for j, c, r, p in zip(
        SLOTS[i], chart["slots"], d["integrals"], planes, strict=True
    ):
        assert j == c["slot"] == r["slot"] == p["slot"]
        assert c["digest"] == r["scalar_sha256"] and p["digest"] == r["plane_sha256"]
        assert p["euler"]["channels"] == r["channels"]
    return dict(chart=chart, planes=planes, check=recover(i, d))


def first_minor(rows):
    # Pivot minor of an integer matrix. This tests only a LOWER bound.
    p = 1009
    n = len(rows)
    for J in combinations(range(len(rows[0])), n):
        z = N([[int(r[j] % p) for j in J] for r in rows], p).det()
        if z:
            return dict(columns=J, determinant=int(z))
    raise ArithmeticError("no nonzero minor")


def rank_check(i, squares):
    d = json.loads((m.base.BULK / f"current_{i}.json").read_bytes())
    K = vector(d["bare"])

    def trim(v):
        v = vector(v)
        return [K[0] * v[j] - K[j] * v[0] for j in range(1, 5)]

    y = [geom.primitive([a for b in row for a in trim(b)]) for row in d["currents"]]
    B = []
    for j in range(15, -1, -1):
        if Z([y[t] for t in B + [j]]).rank() > len(B):
            B.append(j)
    assert len(B) == 5
    A = [y[j] for j in B]
    assert Z(geom.minors(A, 3, 4)).rank() == 10

    # Set a=1, except that 82 has the separate defect (0,1,-1).
    if i == 82:
        X = [w[4:8] + w[:4] + w[8:] for w in A]
    else:
        X = A
    data = geom.algebra(geom.minors(X, 4, 4), 4)
    f = data["polynomial"]
    if i == 82:
        assert f[0] == 0 and f[1] and data["c_of_b"][0] == "-1"
        f = f[1:]
    n = len(f) - 1
    for l in sp.primerange(3, 1000):
        h = P([int(a % l) for a in f], l)
        if h.degree() == n and [b.degree() for b, e in h.factor()[1]] == [n]:
            break
    else:
        raise ArithmeticError("no certificate of irreducibility")

    # Matrix of coefficients in x,v,t with x=a.
    direct = tuple(m.base.DATA[i]["edges"][15])
    assert direct in ((9, 10), (10, 11))
    cols = [M([w[j : j + 4] for w in A]) for j in [0, 4, 8]]
    X, V, T = cols[0], cols[1], cols[2]
    if direct == (9, 10):
        T = V - T  # b=t, c=v-t
        V = cols[2]
        j = "2"
    else:
        j = "1"
    J = next(
        J
        for J in combinations(range(5), T.rank())
        if M([T.tolist()[j] for j in J]).rank() == len(J)
    )
    D = M([[int(l == j) for l in range(5)] for j in J])
    R = D * T
    D = R.transpose() * (R * R.transpose()).inv() * D
    L = M(
        [
            r
            for r in (
                M([[int(i == j) for i in range(5)] for j in range(5)]) - T * D
            ).tolist()
            if any(r)
        ]
    )
    assert not (L * T).rank()
    assert L.nrows() == 5 - T.rank() == 1 + int(i == 82)
    if i == 82:
        H = M([[int(i == j) for i in range(4)] for j in range(4)]) - D * T
        assert (
            M(
                [s + t for s, t in zip((L * X * H).tolist(), (L * V * H).tolist())]
            ).rank()
            == 2
        )
        unknown = [L * X, M((L * X).tolist() + (L * V).tolist()), L * V]
    else:
        unknown = [
            M((L * X).tolist() + (L * X * D * X).tolist()),
            M(
                (L * X).tolist()
                + (L * V).tolist()
                + (L * (X * D * V + V * D * X)).tolist()
            ),
            M((L * V).tolist() + (L * V * D * V).tolist()),
        ]
    tests = []
    for name, A0 in zip(["00", "0" + j, j + j], unknown):
        if name not in squares:
            continue
        assert A0.rank() == 2 + int(name == "0" + j)
        rows = []
        for row in A0.tolist():
            if M(rows + [row]).rank() > len(rows):
                rows.append(geom.primitive(row))
        tests.append(
            dict(
                slot=name,
                rank=A0.rank(),
                **first_minor(rows + [geom.primitive(trim(squares[name]))]),
            )
        )
    AA = [s + t for s, t in zip(X.tolist(), T.tolist())]
    zeros = [0] * 4
    minor = first_minor(
        [geom.primitive(r) for s in AA for r in [s + zeros, zeros + s]]
        + [geom.primitive(trim(squares["00"])) + zeros + zeros]
    )
    return dict(
        index=i,
        basis=B,
        degree=n,
        prime=l,
        real=data["real"],
        binary=minor,
        tests=tests,
    )


def compose(first, extra):
    proof = json.loads((m.base.BULK / "one_square.json").read_bytes())
    records, ranks = [], []
    for i, sq in zip(SLOTS, proof["records"], strict=True):
        assert i == sq["index"]
        d = check(i, *first[i])
        chart, plane = extra[i]
        assert i == chart["index"]
        rec = sq["integral"]
        assert rec["slot"] == plane["slot"] == chart["slots"][0]["slot"] == "00"
        assert rec["scalar_sha256"] == chart["slots"][0]["digest"]
        assert rec["plane_sha256"] == plane["digest"]
        assert rec["channels"] == plane["euler"]["channels"]
        ranks.append(rank_check(i, {"00": rec["channels"]}))
        records.append(dict(first=d, square=dict(chart=chart, plane=plane)))
    for i in (82, 90, 96, 127):
        data = json.loads((m.base.BULK / f"squares_{i}.json").read_bytes())
        squares = {r["slot"]: r["channels"] for r in data["integrals"] if r["q"] == 9}
        assert len(squares) == 3
        ranks.append(rank_check(i, squares))
    return json.dumps(dict(records=records, ranks=ranks), indent=1)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    bank = m.base.calibrate()
    first, extra = {}, {}
    for i in SLOTS:
        f = root / f"htf{i}"
        q = root / f"htfsq{i}"
        first[i] = m.verify_scalar(f, i, SLOTS[i]), [
            m.verify_one(f, j, bank) for j in SLOTS[i]
        ]
        extra[i] = diff.verify_scalar(q, i), m.verify_one(q, "00", bank)
    print(compose(first, extra))
