"""Orient the 97 planar disks in the 39 trivalent coordinate frames."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
import sys
import networkx as nx
import sympy as sy
import soft

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "planar/triangle"))
import tri, support


def receipt(name):
    return json.loads((here / (name + ".json")).read_text())


def stream(name, path):
    data = Path(path).read_bytes()
    assert sha256(data).hexdigest() == receipt(name)["outputs_sha256"]
    for line in data.splitlines():
        row = json.loads(line)
        if isinstance(row, list):
            yield row


def maps(G, H):
    return nx.algorithms.isomorphism.GraphMatcher(G, H).isomorphisms_iter()


def compare(E, x):
    cut = list(soft.critical(E))
    if cut:
        ((r, S, marks),) = cut
        assert r in (1, 3, 5) and marks <= 1
        ix = [i for i, (u, v) in enumerate(E) if (S >> u) & (S >> v) & 1]
        x = x[ix, :]
        if marks:
            a, b = soft.mom[(S >> 10).bit_length() - 1]
            x = x * sy.Matrix([b, -a])
    return x


def raw(path):
    cores = {
        g["core"]: tuple((r[0], r[-1]) for r in g["chains"])
        for g in soft.load("graphs_10")
    }
    out = {}
    for j, g, m, D, W in stream("soft", path):
        if not any(W.get("6", [])):
            continue
        _, E = soft.census.expanded_graph(cores[g], [1 + i for i in m], 10)
        B, _, f = soft.frame(E)
        B, f = sy.Matrix(B), sy.Matrix(f).T
        v = sy.Matrix(18, 2, W["6"]) / D
        assert j not in out and any(compare(E, v))
        out[j] = (g, m, E, B, f, v, nx.Graph(E))
    return out


def check_rows(name, path, rows):
    kept = set()
    for j, g, m, D, W in stream(name, path):
        if any(W[-1]):
            a, b, E, _, _, v, _ = rows[j]
            assert (a, b) == (g, m) and j not in kept
            assert compare(E, sy.Matrix(18, 2, W[-1]) / D - v).is_zero_matrix
            kept.add(j)
    return kept


def dual(T):
    table = {edge: i for i, t in enumerate(T) for edge in tri.edges(t)}
    return table, nx.Graph([(table[a, b], table[b, a]) for a, b in tri.diags(T)])


def transport(T, table, w, r, n):
    _, _, E, B, f, v, _ = r
    back = {b: a for a, b in w.items()}
    d = {(i, table[b, a]): (a, b) for (a, b), i in table.items() if (b, a) in table}
    Z = [d[back[u], back[x]] for u, x in E]
    R = sy.Matrix([[int(a == i) - int(b == i) for i in range(9)] for a, b in Z])
    assert B * R[:, 3:] == sy.zeros(12, 6)
    ext = R[:, :3]
    F = ext[:, 1:]
    A = -(B * F)[10:, :].inv() * (B * f)[10:, :]
    assert B * F * A == -B * f and abs(A.det()) == 1
    V = ext[:, 1] * A[0, :]
    s = tri.orientation(T) * tri.sign([tri.diags(T).index(tuple(sorted(t))) for t in Z])
    h = B.col_join(R[:, 3:].T).det()
    assert abs(h) == (B * B.T).det() and h
    s *= int(sy.sign(h))
    R0 = ext * (sy.Matrix([[0, 0], [1, 0], [0, 1]]) - sy.ones(3, 2) / 3) * A
    assert compare(E, v - sy.Rational(3, n) * s * R0).is_zero_matrix
    return s * V


def match(rows):
    vals = defaultdict(list)
    disks = tri.tri(6)
    assert len(disks) == 2530
    for i, T in enumerate(disks):
        t = support.classification(T)
        if t not in ("irreducible", "one-1", "one-3", "one-5"):
            continue
        table, G = dual(T)
        found = False
        for j, r in rows.items():
            w = list(maps(G, r[-1]))
            if not w:
                continue
            assert not found
            found = True
            z = sum(
                (transport(T, table, y, r, len(w)) for y in w), sy.zeros(18, 2)
            ) / len(w)
            vals[j].append((i, t, len(w), z))
        assert found
    assert len(vals) == 39 and sum(map(len, vals.values())) == 97
    out = {}
    for j, r in rows.items():
        g, _, E, _, _, v, _ = r
        u = sum((z for i, t, n, z in vals[j]), sy.zeros(18, 2))
        assert compare(E, u - v).is_zero_matrix
        ((t, n),) = {(t, n) for i, t, n, z in vals[j]}
        assert n == len(list(maps(r[-1], r[-1])))
        cut = list(soft.critical(E))
        assert t == ("one-" + str(cut[0][0]) if cut else "irreducible")
        out[j] = dict(
            core=g,
            cut=t,
            automorphisms=n,
            radial=str(sy.Rational(3, n)),
            disks=[i for i, t, n, z in vals[j]],
        )
    return out


def known():
    q = sy.Rational
    d = list(map(q, receipt("shift")["known_derivatives"][6]))
    p = [
        -q(3261482016059593, 1482902733312000000),
        q(101866583257931, 482061079019520000),
        0,
    ]
    assert d == [6 * (q(u) - v) for u, v in zip(receipt("star")["finite"][2], p)]
    assert d[1] < 0 and d[2] < 0
    floors = set()
    for n in [40, 41]:
        x = (
            4
            * sum(
                q((-1) ** k, (2 * k + 1) * r ** (2 * k + 1))
                for r in [2, 3]
                for k in range(n)
            )
        ) ** 2
        floors.add(int(sy.floor(10**16 * (d[0] + d[1] * x + d[2] * x * x))))
    (lo,) = floors
    return dict(disk=1385, coefficients=list(map(str, d)), floor16=lo)


def run(soft_path, shift_path, fold_path):
    rows = raw(soft_path)
    assert len(rows) == 39
    a = check_rows("shift", shift_path, rows)
    b = check_rows("fold", fold_path, rows)
    assert set(rows) - a == {1014} and b <= a and len(b) == 31
    marked = a - b
    assert marked == {
        j for row in receipt("holder_sum")["cores"] for j, v in row["active"]
    }
    out = match(rows)
    assert out[1014]["disks"] == [1385]
    indices = sorted(i for j in marked for i in out[j]["disks"])
    assert len(indices) == 12
    return dict(classes=out, known=known(), marked=indices)


if __name__ == "__main__":
    print(json.dumps(run(*sys.argv[1:]), indent=2))
