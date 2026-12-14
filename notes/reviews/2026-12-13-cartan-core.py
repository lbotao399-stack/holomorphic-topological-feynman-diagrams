"""Independent six-loop density replay in fifteen core lengths."""

from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess
import sys

from flint import fmpz_mat, nmod_mat

here = Path(__file__).resolve()
base = here.parents[2] / "explore/five-d-cs-costello/order-six"
p = 10**9 + 7
nodes = [0, 393017008, 504949456, 816319264]
weights = [562500004, 309807828, 354064012, 773628171]


def moments(data):
    for i in range(7):
        assert (i + 1) * sum(w * pow(x, i, p) for w, x in zip(weights, nodes)) % p == 1
    points = {}
    for row in data["cubature"]:
        x, y, z, w = map(Q, row)
        for a in product(*[{t, 1 - t} for t in (x, y, z)]):
            assert a not in points
            points[a] = w
    assert len(points) == data["nodes"]
    count = 0
    for k in product(range(7), repeat=3):
        i, j, l = k
        if sum(k) > 9:
            continue
        assert sum(
            w * x**i * y**j * z**l for (x, y, z), w in points.items()
        ) == Q(1, (i + 1) * (j + 1) * (l + 1))
        count += 1
    assert count == data["tests"]
    return count


def frame(E):
    # Independent tree from the end of the ten-vertex edge list.
    re = [[0] * 15 for _ in range(10)]
    for j, (u, v) in enumerate(E):
        re[u][j] = 1
        re[v][j] = -1
    B = fmpz_mat(re[1:])
    A = B.tolist()
    tree = []
    for j in reversed(range(15)):
        T = tree + [j]
        if fmpz_mat([[r[i] for i in T] for r in A]).rank() == len(T):
            tree = T
    assert len(tree) == 9
    M = fmpz_mat([[r[j] for j in tree] for r in A]).inv()
    paths = [[0] * 15 for _ in range(10)]
    for i in range(1, 10):
        for l, e in enumerate(tree):
            paths[i][e] = int(M[l, i - 1])
    rows = []
    for e, (u, v) in enumerate(E):
        if e in tree:
            continue
        rows.append(
            [a - b + int(k == e) for k, (a, b) in enumerate(zip(paths[v], paths[u]))]
        )
    assert B * fmpz_mat(rows).transpose() == fmpz_mat(9, 6)
    return rows, paths


def main(path):
    data = json.loads((base / "cartan/core.json").read_text())
    tests = moments(data)
    stream = Path(path).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((base / "cartan/star.json").read_text())["outputs_sha256"]
    )
    cores = json.loads((base / "census/receipt_10.json").read_text())["census"][
        "core_rows"
    ]
    orders = {}
    seq = [" ".join(map(str, nodes + weights))]
    expected = []
    for line in stream.splitlines():
        item = json.loads(line)
        if isinstance(item, dict):
            continue
        j, g, m, D, W = item
        E = cores[g]["edges"]
        if g not in orders:
            orders[g] = frame(E)
        C, paths = orders[g]
        marks = [i for i, w in enumerate(m) if w]
        assert sum(m) == len(marks) == 3
        full = []
        for i, (a, b) in enumerate(E):
            if m[i]:
                l = 10 + marks.index(i)
                full.extend([(a, l), (l, b)])
            else:
                full.append((a, b))
        mat = [[int(a == i) - int(b == i) for a, b in full] for i in range(12)]
        extended = [[x for x, n in zip(row, m) for _ in range(1 + n)] for row in C]
        sign = int(fmpz_mat(mat + extended).det())
        assert sign
        signed = [r[:] for r in C]
        if sign < 0:
            signed[-1] = [-z for z in signed[-1]]
        routes = [paths[v] for e in marks for v in E[e]]
        seq.append(" ".join(map(str, [g, j, D, *marks] + sum(signed + routes + W, []))))
        expected.append([g, j])
    assert len(expected) == 598
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "replay"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", str(here.with_suffix(".cpp")), "-o", str(exe)],
            check=True,
        )
        raw = subprocess.run(
            [str(exe)],
            input=("\n".join(seq) + "\n").encode(),
            capture_output=True,
            check=True,
        ).stdout
    result = defaultdict(lambda: [0] * 9)
    for row, ids in zip(raw.splitlines(), expected, strict=True):
        g, j, *v = map(int, row.split())
        assert len(v) == 9 and [g, j] == ids
        result[g] = [(x + y) % p for x, y in zip(v, result[g])]
    actual = sha256(raw).hexdigest()
    assert actual == data["evaluations_sha256"], (actual, raw[:150])
    ranks = {}
    for g, v in sorted(result.items()):
        V = [v[k : k + 3] for k in (0, 3, 6)]
        r = nmod_mat(V, p).rank()
        assert data["ranks"][str(g)] == dict(rank=r, values=V)
        ranks[g] = r
    assert sum(ranks.values()) == data["total"]
    return dict(
        graphs=len(expected),
        nodes=nodes,
        weights=weights,
        modulus=p,
        tests=tests,
        replay_sha256=actual,
        ranks=ranks,
        total=sum(ranks.values()),
    )


if __name__ == "__main__":
    print(json.dumps(main(sys.argv[1]), indent=2))
