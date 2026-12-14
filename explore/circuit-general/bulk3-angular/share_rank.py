"""Evaluate exact modular ranks of share-polynomial spans on the original graphs."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import json
import networkx as nx
from share_space import ROWS, evaluate


def graph_data(row):
    g = nx.Graph(row["edges"])
    core = []
    pins = {}
    for a in range(8):
        for b in sorted(g[a]):
            u, v = a, b
            block = []
            while v >= 8:
                block.append(v)
                (w,) = set(g[v]) - {u}
                u, v = v, w
            assert v != a
            if v < a:
                continue
            for j in block:
                pins[j] = [len(core), a, v]
            core.append((a, v))
    assert len(core) == 12 and set(pins) == set(range(8, 12))
    tree = nx.Graph()
    tree.add_nodes_from(range(8))
    chords = []
    for i, (a, b) in enumerate(core):
        if nx.has_path(tree, a, b):
            chords.append(i)
        else:
            tree.add_edge(a, b, index=i)
    assert len(chords) == 5

    def path(x, y):
        p = nx.shortest_path(tree, x, y)
        f = [0] * 12
        for a, b in zip(p, p[1:]):
            f[tree[a][b]["index"]] = 1 if a < b else -1
        return f

    cycles = []
    for i in chords:
        a, b = core[i]
        p = path(b, a)
        p[i] = 1
        cycles.append(p)
    return cycles + [path(i, 7) for i in range(8)] + [pins[i] for i in range(8, 12)]


def data(ids):
    for i in ids:
        row = ROWS[i]
        yield " ".join(
            map(str, [i, evaluate(row)[-1]] + sum(graph_data(row), []))
        ) + "\n"


def replay():
    inputs = "".join(data(range(len(ROWS))))
    with TemporaryDirectory() as tmp:
        binary = str(Path(tmp) / "rank")
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-ftrapv",
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                binary,
            ],
            check=True,
        )
        result = subprocess.run(
            [binary], input=inputs, capture_output=True, check=True, text=True
        ).stdout
    return summarize(result)


def summarize(result):
    rows = [list(map(int, line.split())) for line in result.splitlines()]
    assert [i for i, b, r in rows] == list(range(410))
    assert all(0 < r <= b == evaluate(ROWS[i])[-1] for i, b, r in rows)
    return dict(
        prime=1000003,
        determinants=sum((b + 3) ** 2 for i, b, r in rows),
        total=sum(r for i, b, r in rows),
        histogram=dict(sorted(Counter(r for i, b, r in rows).items())),
        lower=[r for i, b, r in rows],
    )


if __name__ == "__main__":
    print(json.dumps(replay(), indent=1))
