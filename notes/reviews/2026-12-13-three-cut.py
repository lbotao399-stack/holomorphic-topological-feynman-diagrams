"""Disk 1055 checks on all eighteen lengths before any network reduction."""

import json, itertools, sys
from hashlib import sha256
from pathlib import Path

cartan = (
    Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/cartan"
)
sys.path.insert(0, str(cartan))
import soft
from flint import fmpq_mat as M, fmpq as Q


def pairings(u):
    if not u:
        yield ()
        return
    a, *r = u
    for j, b in enumerate(r):
        for p in pairings(r[:j] + r[j + 1 :]):
            yield ((a, b), *p)


def run(t, path, side=None):
    j = 618
    _, g, m, D, W = next(
        z for z in map(json.loads, open(path)) if isinstance(z, list) and z[0] == j
    )
    core = json.load((cartan.parent / "census/receipt_10.json").open())["census"][
        "core_rows"
    ][g]["edges"]
    chains, E = soft.census.expanded_graph(core, [1 + h for h in m], 10)
    B = M([[int(i == a) - int(i == b) for a, b in E] for i in range(12)])
    A = B.tolist()
    tree = []
    for e in range(17, -1, -1):
        nxt = tree + [e]
        if M([[r[k] for k in nxt] for r in A]).rank() == len(nxt):
            tree = nxt
    R = [[0] * 12 for i in range(18)]
    for e, row in zip(tree, M([[r[k] for k in tree] for r in A]).inv().tolist()):
        R[e] = row
    R = M(R)
    L = (
        (M([[int(i == k) for k in range(18)] for i in range(18)]) - R * B)
        .transpose()
        .tolist()
    )
    C = M([L[e] for e in range(18) if e not in tree])
    if M(A + C.tolist()).det() < 0:
        for e in range(18):
            C[0, e] = -C[0, e]
    T = M([[int(i == k) * t[k] for k in range(18)] for i in range(18)])
    U = C * T * C.transpose()
    G = C.transpose() * U.inv() * C
    R = R - G * T * R
    w = M(18, 2, W["6"])
    if side is not None:
        assert E[6] == (2, 6) and E[7] == (2, 7)
        for e, z in ((6, -1), (7, 1)):
            w[e, 0] = z * side * D
            w[e, 1] = z * D
    V = C * T * w
    H = [
        [V[i, a]] + [C[i, k] * R[k, 10 + a] for k in range(17)]
        for a in range(2)
        for i in range(6)
    ]
    val = Q(0)
    sets = 0
    for K in itertools.combinations(range(17), 6):
        c = M([[C[i, k] for k in K] for i in range(6)]).det()
        if not c:
            continue
        h = M([[r[0]] + [r[k + 1] for k in range(17) if k not in K] for r in H]).det()
        if not h:
            continue
        sets += 1
        p = sum(G[a, b] * G[d, e] * G[f, x] for (a, b), (d, e), (f, x) in pairings(K))
        val += (-1) ** (sum(K) + 1) * c * h * p
    return U.det(), (-U.det() ** 5) * val / (8 * D * t[-1]), sets


def main(path):
    assert (
        sha256(path.read_bytes()).hexdigest()
        == json.loads((cartan / "soft.json").read_text())["outputs_sha256"]
    )
    data = json.loads((cartan / "three_cut.json").read_text())
    out = []
    for d in data["checks"]:
        t = d["lengths"]
        sides = []
        counts = []
        for a in [0, 1, None]:
            metric, value, count = run(t, path, a)
            assert metric == d["metric"]
            sides.append(str(value))
            counts.append(count)
        assert sides == d["sides"] + [d["average"]]
        out.append(dict(metric=str(metric), nonzero_minors=counts, values=sides))
    return out


if __name__ == "__main__":
    print(json.dumps(main(Path(sys.argv[1])), indent=2))
