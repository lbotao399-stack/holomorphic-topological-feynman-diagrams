"""Original-edge charge cuts and low-rank obstructions on all 424 wheel first tensors."""

from itertools import combinations
from pathlib import Path
import json
from flint import fmpz_mat

rows = json.loads(
    (
        Path(__file__).resolve().parents[2]
        / "explore/circuit-general/twistor-completion/kernels.json"
    ).read_bytes()
)
rows = [
    r
    for r in rows
    if r["classification"] in {"R1", "R2", "R3"}
    and any(int(c.split("/")[0]) for c in r["channels"].values())
]
assert len(rows) == 424


def survives(r, cut, closed):
    edges = r["original_edges"]
    groups = [1 << i for i in range(12)]
    for i, (u, v) in enumerate(edges):
        if i not in cut:
            a, b = groups[u], groups[v]
            if a != b:
                groups = [a | b if g in (a, b) else g for g in groups]
    n = len(set(groups))
    required = 2 + int(r["classification"][1]) if closed else 3
    if len(cut) + 1 - n < required or n < 4:
        return False
    s = {g: [0, 0, 0] for g in groups}
    for g, u in zip(groups, r["full_balanced_sources"]):
        for k in range(3):
            s[g][k] += u[k]
    return fmpz_mat(list(s.values())).rank() == 3


def census():
    first = {r["index"] for r in rows if r["core"] == "K4"}
    others = {r["index"] for r in rows} - first
    assert len(first) == 121 and len(others) == 303

    def test(core, m, closed):
        seeds = list(combinations(range(16), m))
        steps = []
        for r in rows:
            if r["index"] not in core:
                continue
            nxt = [s for s in seeds if survives(r, s, closed)]
            if len(nxt) < len(seeds):
                steps.append([r["index"], len(nxt)])
            seeds = nxt
            if not seeds:
                break
        return dict(size=m, counts=steps, survivors=seeds)

    return dict(
        K4=test(first, 8, False),
        other_eight=test(others, 8, False),
        other_nine=test(others, 9, False),
        all_nine=test(first | others, 9, False),
        closed_nine=test(first | others, 9, True),
    )


if __name__ == "__main__":
    print(json.dumps(census(), indent=1))
