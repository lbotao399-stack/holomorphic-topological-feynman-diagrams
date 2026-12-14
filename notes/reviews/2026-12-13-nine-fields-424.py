"""Constant padding alone, and common failures of nine-label pencils."""

from importlib import import_module
from itertools import combinations
from collections import defaultdict
from pathlib import Path
import json
from flint import fmpz_mat

q = import_module("2026-12-13-nine-fields")
graphs = import_module("2026-12-13-twistor-uniform").rows


def padded(r, S):
    a = list(range(12))
    for j, (u, v) in enumerate(r["original_edges"]):
        if j in S:
            continue
        x, y = a[u], a[v]
        if x != y:
            a = [x if t == y else t for t in a]
    if len(set(a)) < 4:
        return False
    b = {k: [0, 0, 0] for k in a}
    for t, h in zip(a, r["full_balanced_sources"]):
        for j in range(3):
            b[t][j] += h[j]
    return fmpz_mat(list(b.values())).rank() == 3


def check():
    sets = []
    for n in [8, 9]:
        A = list(combinations(range(16), n))
        for r in graphs:
            A = [s for s in A if padded(r, s)]
            if not A:
                break
        sets.append([list(s) for s in A])
    assert sets == [[], q.E]
    folder = (
        Path(__file__).resolve().parents[2]
        / "explore/circuit-general/twistor-completion/first"
    )
    rows = {}
    for f in [
        "first",
        "wheels",
        "prior",
        "wheel_r14",
        "wheel_r24",
        "wheel_r25",
        "wheel_r35",
    ]:
        for d in json.loads((folder / (f + ".json")).read_bytes()):
            assert d["index"] not in rows
            rows[d["index"]] = d
    assert sorted(rows) == sorted(r["index"] for r in graphs)
    _, proof = q.run([rows[i] for i in sorted(rows)])
    failures = defaultdict(set)
    for g in proof["cases"]:
        for k, b, j in g["failure_orbits"]:
            failures[j].add(k)
    assert max(map(len, failures.values())) == 10
    assert sum(map(len, failures.values())) == 86
    assert {1 + j for j, r in enumerate(proof["fields"]) if r["real"]} == set(failures)
    assert set(range(1, 28)) - set(proof["real_failures"]) == {24, 26}
    return proof


if __name__ == "__main__":
    print(json.dumps(check(), indent=1))
