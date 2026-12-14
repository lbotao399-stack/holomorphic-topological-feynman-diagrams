"""Exact original-edge recovery with one common index set on the historical family."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
from flint import fmpz_mat as Z, fmpq_mat as Q
from math import lcm
import sys
import json

root = Path(__file__).resolve().parent.parent


def chart(r, sources):
    E = r["original_edges"]
    D = [[int(i == u) - int(i == v) for u, v in E] for i in range(12)]
    if sources is None:
        degrees = Counter(x for e in E for x in e)
        labels = [i for i in range(11) if degrees[i] != 2]
        assert all(
            degrees[i] == 3 and not any(r["full_balanced_sources"][i]) for i in labels
        )
        H = Z([D[i] for i in labels])
    else:
        assert Z(sources).rank() == 3 and not any(map(sum, zip(*sources)))
        G = Z(sources[:11]).transpose()
        K, n = G.nullspace()
        assert n == 8
        H = Z(K.transpose().tolist()[:n]) * Z(D[:11])
    assert H.rank() == H.nrows()
    return H.transpose().tolist()


def reduce_many(initial, tables):
    entries = initial
    trail = []
    for i, T in tables:
        n = len(entries)
        entries = [E for E in entries if Z([T[j] for j in E]).rank() == len(E)]
        if len(entries) < n:
            trail.append([i, len(entries)])
        if not entries:
            break
    return entries, trail


def count(size, groups):
    entries = list(combinations(range(16), 16 - size))
    reports = []
    for tables in groups:
        entries, trail = reduce_many(entries, tables)
        reports.append(dict(count=len(entries), trail=trail))
    selected = [tuple(i for i in range(16) if i not in E) for E in entries]
    selected.sort()
    return dict(
        size=size,
        groups=reports,
        first=selected[0] if selected else None,
        sha256=sha256(json.dumps(selected).encode()).hexdigest(),
    )


def solve(selected, T):
    missing = [i for i in range(16) if i not in selected]
    J = []
    for j in range(len(T[0])):
        D = Z([[T[i][k] for i in missing] for k in J + [j]])
        if D.rank() > len(J):
            J.append(j)
            if len(J) == len(missing):
                break
    assert D.nrows() == D.ncols() == len(missing)
    S = Z([[T[i][k] for i in selected] for k in J])
    R = -Q(D).inv() * Q(S)
    assert Q(D) * R + Q(S) == Q(len(missing), len(selected))
    return R.tolist()


def reconstruction(selected, groups):
    digest = sha256()
    count = 0
    denom = 1
    largest = 0
    for table in groups:
        for i, T in table:
            X = solve(selected, T)
            coeff = [a for row in X for a in row]
            denom = lcm(denom, *(int(a.q) for a in coeff))
            largest = max(largest, *(abs(a) for a in coeff))
            count += 1
            digest.update(json.dumps([i, [str(a) for a in coeff]]).encode())
    return dict(
        rows=count,
        denominator=str(denom),
        max_abs=str(largest),
        map_sha256=digest.hexdigest(),
    )


if __name__ == "__main__":
    rows = json.loads((root / "kernels.json").read_bytes())
    changed = {
        v["index"]: v["full_sources"]
        for f in (root / "generic").glob("*.jsonl")
        for v in map(json.loads, f.read_bytes().splitlines())
    }
    assert len(changed) == 22
    W = [[], [], []]
    U = []
    for i, r in enumerate(rows):
        assert i == r["index"]
        active = any(int(x.split("/")[0]) for x in r["channels"].values())
        assert active == (i not in changed)
        W[0 if active else 1].append((i, chart(r, r["full_balanced_sources"])))
        if not active:
            W[2].append((i, chart(r, changed[i])))
        U.append((i, chart(r, None)))
    out = {}
    for name, groups, start in [("fixed", W, 9), ("independent", [U], 12)]:
        out[name] = []
        for m in range(start, 17):
            data = count(m, groups)
            print(
                name,
                m,
                [x["count"] for x in data["groups"]],
                data["first"],
                flush=True,
                file=sys.stderr,
            )
            out[name].append(data)
            if data["first"]:
                data["replay"] = reconstruction(data["first"], groups)
                break
    print(json.dumps(out, indent=1))
