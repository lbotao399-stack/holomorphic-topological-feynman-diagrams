"""Independent first-current receipts and rational/algebraic edge tests."""

from flint import fmpz_poly, fmpz_mat, fmpq
from itertools import combinations
from math import lcm
from pathlib import Path
from hashlib import sha256
import json
from functools import cache

root = Path(__file__).resolve().parent
base = root.parents[1] / "explore/circuit-general/twistor-completion/first"


def read(path):
    return json.loads(path.read_bytes())


def integrals(rows):
    checks = []
    for tag, n in [("", 6), ("-115", 115)]:
        path = root / f"2026-12-13-twistor-first{tag}.jsonl"
        batch = [json.loads(s) for s in path.read_bytes().splitlines()]
        assert len(batch) == n
        checks.extend(batch)
    assert [r["index"] for r in rows] == [v["index"] for v in checks]
    for r, v in zip(rows, checks):
        assert r["bare"] == v["bare"] and r["cotrees"] == v["cotrees"]
        assert (
            sha256(json.dumps(r["all_currents"]).encode()).hexdigest()
            == v["current_sha256"]
        )
    assert sum(r["terms"] for r in rows) == 2141015
    assert sum(r["terms"] * r["cotrees"] for r in rows) == 221081600
    assert sum(x["nodes"] for v in checks for x in v["geometry"]) == 298704


def determinants(row, eights):
    M = []
    for e in row["all_currents"]:
        v = [fmpq(x) for z in e for x in z]
        m = lcm(*(int(x.q) for x in v))
        M.append([int(x * m) for x in v])
    a, b = map(fmpq, row["bare"])
    for edges in eights:
        assert (
            fmpz_mat(
                [
                    [
                        int(M[j][i] * b.p * a.q - M[j][i + 1] * a.p * b.q)
                        for i in (0, 2, 4)
                    ]
                    for j in edges
                ]
            ).rank()
            == 3
        )
    mat = [[[v[j] + k * v[j + 1] for j in (0, 2, 4)] for v in M] for k in (-1, 0, 1, 2)]

    @cache
    def polynomial(S):
        lo, z, r, s = [int(fmpz_mat([P[i] for i in S]).det()) for P in mat]
        d, t = divmod(s - 3 * r + 3 * z - lo, 6)
        b, u = divmod(r - lo, 2)
        c, v = divmod(r + lo, 2)
        assert t == u == v == 0
        return fmpz_poly([z, b - d, c - z, d])

    return polynomial


def audit(rows):
    data = read(base / "uniform.json")
    prev = read(root / "2026-12-13-twistor-uniform.json")["K4"]
    assert data["eight"] == prev["survivors"] and data["cuts"] == prev["counts"]
    triples = list(combinations(range(16), 3))
    fours = list(combinations(range(16), 4))
    for r in rows:
        p = determinants(r, data["eight"])

        def rational(T):
            f = p(T)
            return (
                f.degree() == 3
                and len(f.factor()[1]) == 1
                and f.factor()[1][0][0].degree() == 3
            )

        def algebraic(T):
            polys = [p(S) for S in combinations(T, 3)]
            if max(u.degree() for u in polys) < 3:
                return False
            a, b, c, d = polys
            return a.gcd(b).gcd(c.gcd(d)).degree() == 0

        triples = list(filter(rational, triples))
        fours = list(filter(algebraic, fours))
    assert list(map(list, triples)) == data["three"]
    assert list(map(list, fours)) == data["four"]
    nested = [
        dict(three=list(T), four=list(F), eight=E)
        for E in data["eight"]
        for F in fours
        if set(F) <= set(E)
        for T in triples
        if set(T) <= set(F)
    ]
    assert nested == data["nested"]
    print("checked", len(rows), len(triples), len(fours), len(nested))


if __name__ == "__main__":
    rows = read(base / "first.json")
    integrals(rows)
    audit(rows)
