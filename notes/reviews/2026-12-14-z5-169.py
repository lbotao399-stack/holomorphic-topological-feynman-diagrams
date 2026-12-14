"""Independent compressed-chart, Mellin and Euler checks on path 169."""

from importlib import import_module
from math import prod
from itertools import combinations
from hashlib import sha256
import json, sys, re

u = import_module("2026-12-13-z5-nonincident")
z = import_module("2026-12-13-z5-extension")
m = u.m
SLOTS = {169: [27, 28, 29, 33, 34, 35, 36, 37, 38, 42, 43, 44, 45, 46]}
Q = m.Q
T = m.path.CORES["V7_2"]
route = next(
    d["route"]
    for d in json.load(open(m.base.BULK / "path_bare.json"))["rows"]
    if d["index"] == 169
)
m.routes[169] = route
assert route["core"] == "V7_2" and m.base.DATA[169]["edges"][15] == [9, 10]


class Stream:
    def __init__(self, path, n):
        self.path = path
        self.n = n

    def __iter__(self):
        line = self.path.read_bytes()
        n = 0
        for match in re.finditer(rb"\[\[([1-8](?:,[1-8]){10})\],(-?\d+)\]", line):
            n += 1
            a = bytes(x - 48 for x in match[1][::2])
            assert sum(a) == 45
            yield a, int(match[2])
        assert n == self.n


def readrec(folder, s):
    path = folder / f"{s}.scalar.json"
    left, b = path.read_bytes().split(b'"terms":[')
    b, right = b.rsplit(b'],"denominator":')
    rec = json.loads(left + b'"terms":[],"denominator":' + right)
    assert rec["q"] == 9 and list(map(tuple, rec["core_edges"])) == T
    head = json.dumps(rec, sort_keys=True, separators=(",", ":")).encode()
    left, right = head.split(b'"terms":[]')
    digest = sha256(left + b'"terms":[' + b + b"]" + right).hexdigest()
    meta = json.loads((folder / f"{s}.meta.json").read_bytes())
    assert meta["scalar_sha256"] == digest
    rec["terms"] = Stream(path, meta["scalar_terms"])
    return rec, digest


def verify_scalar(folder, index):
    route = m.routes[index]
    charts = [m.inverse(index, times[:11], SLOTS[index]) for times in m.path.POINTS]

    def compare(times, rec):
        R = [None] * 11
        for j, k in enumerate(route["target_slot"]):
            R[k] = times[j]
        inc = m.Matrix(m.base.incidence(T, list(range(7))))
        scaled = m.Matrix([[v / Q(r) for v in row] for row, r in zip(inc.tolist(), R)])
        U = (inc.transpose() * scaled).det() * prod(R)
        top = sum(c * prod(t**i for t, i in zip(R, a)) for a, c in rec["terms"])
        return Q(top, rec["denominator"]) / U**9

    tests = []
    for n in range(3, 7):
        for S in combinations(range(7), n):
            edges = [i for i, (a, b) in enumerate(T) if a in S and b in S]
            if len(edges) >= n and m.nx.is_connected(m.nx.Graph(T).subgraph(S)):
                tests.append((edges, 9 * (len(edges) - n + 1)))
    out = []
    for s in SLOTS[index]:
        rec, digest = readrec(folder, s)
        margin = min(
            sum(a[i] for i in edges) - bound
            for a, _ in rec["terms"]
            for edges, bound in tests
        )
        assert margin > 0
        vals = [compare(t, rec) for t in m.path.POINTS]
        assert vals == [v[s] for v, n in charts]
        out.append(
            dict(
                slot=s,
                charts=list(map(str, vals)),
                minimum=margin,
                terms=rec["terms"].n,
                digest=digest,
            )
        )
        del rec

    return dict(
        index=index, solves=sum(c for v, c in charts), cuts=len(tests), slots=out
    )


def one(f, slot, bank):
    row = json.loads((f / f"{slot}.done.json").read_bytes())
    plane = json.loads((f / f"{slot}.plane.json").read_bytes())
    rec, digest = readrec(f, slot)
    assert not row["diagonal_terms"]
    assert (
        m.digest(sorted(plane)) == row["plane_sha256"]
        and digest == row["scalar_sha256"]
        and len(plane) == row["plane_rows"]
    )
    values = [
        u.high.angular(
            9,
            dict(
                terms=((list(a) + [8], c) for a, c in rec["terms"]),
                denominator=rec["denominator"],
            ),
            plane,
            p,
        )
        for p in m.path.SETTINGS
    ]
    del rec
    answer = m.path.euler(bank, plane, dict(index=slot, channels=row["channels"]))
    return dict(
        slot=slot,
        rows=len(plane),
        digest=row["plane_sha256"],
        angular=values,
        euler=answer,
    )


def verify(folder):
    if "--reuse" in sys.argv:
        chart, parts = z.reuse(folder, SLOTS[169])
    else:
        chart = verify_scalar(folder, 169)
        bank = m.base.calibrate()
        parts = [one(folder, s, bank) for s in SLOTS[169]]
    assert chart["cuts"] == 40 and chart["solves"] == 2600
    assert sum(d["terms"] for d in chart["slots"]) == 6600821
    assert min(d["minimum"] for d in chart["slots"]) == 1
    return u.assemble(169, chart, parts, SLOTS)


if __name__ == "__main__":
    print(json.dumps(verify(z.Archive(sys.argv[1]) / "htf169"), indent=2))
