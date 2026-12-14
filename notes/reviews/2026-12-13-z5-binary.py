"""Joint edge supports for every subfamily of the six triangle configurations."""

from collections import Counter
from importlib import import_module
from itertools import combinations
from pathlib import Path
from flint import fmpq_mat as Matrix
import json, sys

q = import_module("2026-12-13-z5-geometry")
b = import_module("2026-12-13-z5-mixed")
g, m = q.g, q.m
indices = (69, 70, 71, 73, 74, 75)
new = (69, 70, 71, 74)


def details(C):
    C = sorted(C, key=lambda mask: (mask.bit_count(), mask))
    return dict(
        counts=g.table(Counter(mask.bit_count() for mask in C)),
        first=[j for j in range(16) if C[0] & (1 << j)],
        digest=m.digest(C),
    )


def pair(i, j):
    X = g.pencil(g.load(i), g.load(j))
    cols = []
    for p in range(16):
        S = [g.coords(U[p]) for U in X]
        assert all(not any(r[4:6] + r[7:9]) for r in S)
        cols.append([tuple(r[t] for t in (0, 1, 2, 3, 6)) for r in S])
    # Store transitions by row space. At every stage append the next two rows.
    states = {(): 0}
    classes = [0]
    for pair in cols:
        jumps = []
        for k in tuple(states):
            z = m.member([*k, *pair])
            jumps.append(states.setdefault(z, len(states)))
        classes.extend([jumps[k] for k in classes])
    ok = {}
    for k in states:

        def rank(*t):
            return Matrix([[v[j] for j in t] for v in k]).rank() if k else 0

        ok[k] = rank(1, 2) == rank(3, 4) == 2 and rank(1, 2, 3, 4) < len(k)
    assert len(classes) == 1 << 16
    good = [ok[k] for k in states]
    return {mask for mask, k in enumerate(classes) if good[k]}, [
        sum(len(k) == d for k in ok if ok[k]) for d in range(6)
    ]


def aggregate():
    universe = set(range(1 << 16))
    high = {k for k in universe if k >> 10}
    pad = {
        i: {k for k in high if g.separate(i, {j for j in range(16) if k >> j & 1})}
        for i in indices
    }
    K = {i: g.vector(g.load(i)["bare"]) for i in indices}
    assert all(not any(v[3:]) for v in K.values())
    triples = [
        str(Matrix([K[i][:3] for i in T]).det()) for T in combinations(indices, 3)
    ]
    assert all(v != "0" for v in triples)
    allpairs = universe
    records = []
    for i, j in combinations(indices, 2):
        best, ranks = pair(i, j)
        assert best <= high
        records.append(
            dict(
                indices=[i, j],
                spaces=ranks,
                all=details(best),
                padded=details(best & pad[i] & pad[j]),
            )
        )
        allpairs = allpairs & best
    more = []
    for n in range(3, 7):
        extra = []
        for T in combinations(indices, n):
            successful = high.intersection(*(pad[i] for i in T))
            extra.append(dict(indices=T, padded=details(successful)))
        more.extend(extra)
    return dict(
        triples=triples,
        pairs=records,
        common=details(allpairs),
        common_padded=details(allpairs.intersection(*pad.values())),
        larger=more,
        high=details(high),
    )


def binary(entry):
    # Construct the primitive matrices directly from first currents,
    # checking the polynomial bases in the binary multiplication argument.
    doc = g.load(entry["index"])
    K = g.vector(doc["bare"])
    assert not K[3] and not K[4]
    E = []
    for j in entry["basis"]:
        row = g.primitive(
            [
                K[0] * v[k] - K[k] * v[0]
                for v in map(g.vector, doc["currents"][j])
                for k in (1, 2, 4, 3)
            ]
        )
        E.append(row)
    assert all(not any(r[2::4] + r[3::4]) for r in E[:4]) and E[4][2]
    A = Matrix([r[0::4] for r in E[:4]])
    B = Matrix([r[1::4] for r in E[:4]])
    L = Matrix(entry["L"])
    U, V = (L * A).tolist(), (L * B).tolist()
    assert L.det() and U[:3] == V[1:] and not any(U[3] + V[0])
    T = Matrix(U[:3])
    a, b, c = g.primitive(T.inv().tolist()[0])
    assert entry["functional"] == [a, b, c] and a * c != b * b
    p, r = entry["ratio"]
    assert E[4][2] * p == E[4][3] * r
    return dict(index=entry["index"], determinant=a * c - b * b)


def families():
    # Eliminate the rows of the transposed matrix, preserving the rank on every subset.
    def basis(V, d):
        H, r = Matrix(V).transpose().rref()
        assert r == d
        return Matrix(H.tolist()[:r]).transpose().tolist()

    rows = {}
    for i in indices:
        doc = g.load(i)
        (Y,) = g.pencil(doc)
        rows[i] = (
            basis([g.coords(z) for z in Y], 5),
            basis(
                [[v for row in e for v in g.vector(row)] for e in doc["currents"]], 8
            ),
        )
    data = json.loads((m.base.BULK / "z5_triangles.json").read_bytes())
    out = []
    for rec in data["sets"]:
        en = range(16)
        group = None
        for i in indices:
            A, B = rows[i]
            good = {
                t
                for t in combinations(en, rec["size"])
                if t[-1] >= 10
                and Matrix([A[j] for j in t]).rank() == rec["rank"]
                and (not rec["pad"] or Matrix([B[j] for j in t]).rank() == rec["size"])
            }
            assert len(good) == rec["counts"][str(i)]
            group = good if group is None else group & good
        assert len(group) == rec["common"] and list(min(group)) == rec["example"]
        out.append(
            dict(size=rec["size"], common=len(group), digest=m.digest(sorted(group)))
        )
    return out


def single():
    data = json.loads((m.base.BULK / "z5_triangles.json").read_bytes())
    discs = []
    stats = []
    for i, v in zip(indices, data["graphs"], strict=True):
        assert i == v["index"]
        t = b.single(i, discs)
        det = binary(v)["determinant"]
        assert (det > 0) == v["geometry"]["touches"]
        stats.append(
            dict(
                index=i,
                ratio=v["ratio"],
                determinant=det,
                always=t["always"],
                rational=t["rational"],
                orbit_digest=m.digest(t["orbits"]),
                real=Counter(o["real"] for o in t["orbits"]),
            )
        )
    assert len(set(tuple(v["ratio"]) for v in stats)) == len(indices)
    assert len(discs) == 84
    return dict(results=stats, primes=g.products(discs))


if __name__ == "__main__":
    bank = m.base.calibrate()
    graphs = []
    for i, folder in zip(new, map(Path, sys.argv[1:]), strict=True):
        chart = m.verify_scalar(folder, i, q.slots[i])
        parts = [m.verify_one(folder, j, bank) for j in q.slots[i]]
        graphs.append(q.assemble(i, chart, parts))
    print(
        json.dumps(
            dict(
                graphs=graphs,
                joint=aggregate(),
                individual=single(),
                support=families(),
            ),
            indent=1,
        )
    )
