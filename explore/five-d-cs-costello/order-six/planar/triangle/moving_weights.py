"""Exact separation tests for affine weights on all disk transports."""

from pathlib import Path
from functools import cache
from flint import fmpq_mat
import networkx as nx
import json
import moving_sign as ms
import tri


def dual(T):
    index = {e: i for i, t in enumerate(T) for e in tri.edges(t)}
    return nx.Graph((index[a, b], index[b, a]) for a, b in tri.diags(T))


def maps(T, R):
    # Confirm every triangle is sent to a triangle and all dual maps occur.
    def G(A):
        return nx.Graph(list(tri.edges((0, 1, 2))) + tri.diags(A))

    def perm(A, B):
        return nx.algorithms.isomorphism.GraphMatcher(A, B).isomorphisms_iter()

    def face(t):
        return tuple(sorted(t))

    f = {face(t): i for i, t in enumerate(R)}
    e = tri.diags(R)
    got = set()
    rows = []
    for p in perm(G(T), G(R)):
        if {p[0], p[1], p[2]} != {0, 1, 2}:
            continue
        h = tuple(f[face([p[i] for i in t])] for t in T)
        got.add(h)
        rows.append(
            ((p[1], p[0]), [e.index(face((p[a], p[b]))) for a, b in tri.diags(T)])
        )
    assert len(got) == len(rows)
    assert got == {tuple(q[i] for i in range(len(T))) for q in perm(dual(T), dual(R))}
    return rows


def geometry(V, d):
    T = V[d["disks"][0]]
    paths = [maps(V[i], T) for i in d["disks"]]
    assert {a for group in paths for a, b in group} == {
        (i, j) for i in range(3) for j in range(3) if i != j
    }
    assert all(len(group) == d["automorphisms"] for group in paths)
    return paths


def dual_row(V, d, paths, e, t):
    y = []
    z = 0
    for disk, group in zip(d["disks"], paths):
        row = [ms.beta(V[disk], [t[k] for k in q], q.index(e), False) for a, q in group]
        z += sum(row)
        y.extend(v - row[0] for v in row[1:])
    return [z] + y


def direction(y):
    # A positive linear combination is concentrated on the first coordinate.
    n = len(y)
    B = fmpq_mat(list(zip(*y)))
    H, r = B.transpose().rref()
    assert r == n
    cols = [next(i for i, v in enumerate(row) if v) for row in H.tolist()]
    C = fmpq_mat([B.tolist()[i] for i in cols])
    target = fmpq_mat([[int(i == 0)] for i in cols])
    x = C.solve(target)
    assert B * x == fmpq_mat([[int(i == 0)] for i in range(B.nrows())])
    s = 1 if x[0, 0] > 0 else -1
    assert all(x[i, 0] * s > 0 for i in range(n))
    return s


def setup():
    location = Path(ms.__file__).resolve().parents[2] / "cartan/disk_map.json"
    classes = {
        j: d
        for j, d in json.loads(location.read_text())["classes"].items()
        if d["cut"] == "irreducible"
    }
    return tri.tri(6), classes


def run(build=dual_row):
    V, classes = setup()
    controls = json.loads(
        Path(__file__).with_name("moving_weights_inputs.json").read_text()
    )
    assert controls.keys() == {j for j, d in classes.items() if d["automorphisms"] > 1}
    result = {}
    for j, d in classes.items():
        paths = geometry(V, d)
        edges = [i for i in range(18) if all(i <= q.index(i) for _, q in paths[0])]
        if d["automorphisms"] == 1:
            continue
        data = controls[j]
        assert {str(e) for e in edges} == data.keys()
        count = 0
        rows = []
        for e in edges:
            groups = data[str(e)]
            for s, group in zip([1, -1], groups, strict=True):
                assert all(len(t) == 18 and min(t) > 0 for t in group)
                y = [build(V, d, paths, e, t) for t in group]
                assert direction(y) == s
                rows.append(y)
                count += len(group)
        result[j] = dict(representatives=edges, settings=count, rows=ms.digest(rows))
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
