"""Exact failure fields for simultaneous nine-edge directional tests."""

from pathlib import Path
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import gcd, lcm, comb
from flint import fmpz_mat, fmpq_poly
import json, argparse, runpy

HERE = Path(__file__).resolve().parent
field = runpy.run_path(str(HERE / "2026-12-13-wheel-rank.py"))
independent = runpy.run_path(str(HERE / "2026-12-13-cubic-fields.py"))["independent"]
pre = runpy.run_path(str(HERE / "2026-12-13-uniform-pencils.py"))
K = pre["K"]
E = pre["E"]
closed = pre["closed"]


def digest(v):
    return sha256(
        json.dumps(v, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def describe(rec, polys, records, owners):
    i = rec["index"]
    k = K[i]
    d = int(k["classification"][1])
    B = list(map(Fraction, rec["bare"]))
    assert not any(B[d + 1 :])
    ind = next(k for k, v in enumerate(B) if v)
    M = []
    for edge in rec["all_currents"]:
        assert not any(Fraction(x) for cell in edge for x in cell[d + 1 :])
        C = [
            [B[ind] * Fraction(v[j]) - B[j] * Fraction(v[ind]) for v in edge]
            for j in range(d + 1)
            if j != ind
        ]
        D = lcm(*(x.denominator for row in C for x in row))
        M.append([[int(x * D) for x in row] for row in C])
    minors = field["pencil"](M)
    bad = []
    for j, cut in enumerate(E, 1):
        m = fmpz_mat([sum(M[e], []) for e in cut])
        arr, piv = m.transpose().rref()[0::2]
        assert piv >= d + 1
        chosen = [
            cut[next(h for h in range(len(cut)) if arr[l, h])] for l in range(piv)
        ]
        if piv > d + 1:
            assert fmpz_mat(minors(chosen)).rank() == comb(d + 2, 2), (i, j, piv)
            continue
        assert cut not in closed
        D = []
        for row in minors(chosen):
            g = gcd(*row) or 1
            D.append([x // g for x in row])
        cert = field["defects"](d - 1, D)
        n = comb(d + 1, 2)
        assert n in (3, 6) and cert["degrees"] == [n]
        poly = tuple(map(int, cert["polynomial"]))
        if poly not in polys:
            polys[poly] = len(records)
            records.append(cert)
            owners.append(i)
        t = polys[poly]
        assert cert == records[t] and owners[t] == i
        bad.append((j, chosen, t + 1))
    return dict(index=i, rank=d, failure_orbits=bad)


def real(coeff):
    p = fmpq_poly([int(c) for c in coeff])
    sturm = [p, p.derivative()]
    while sturm[-1].degree():
        r = -(sturm[-2] % sturm[-1])
        assert r
        sturm.append(r)

    def changes(direction):
        signs = [f[f.degree()] * direction ** f.degree() > 0 for f in sturm]
        return sum(x != y for x, y in zip(signs, signs[1:]))

    return changes(-1) - changes(1)


def run(rows):
    polys = {}
    records = []
    owners = []
    tested = [describe(rec, polys, records, owners) for rec in rows]
    counts = Counter(j for r in tested for j, _, _ in r["failure_orbits"])
    fields = [
        dict(
            degree=r["degree"],
            real=real(r["polynomial"]),
            sha256=digest(r),
            primes=r["factors"][0]["checks"],
        )
        for r in records
    ]
    real_failures = sorted(
        {j for r in tested for j, _, t in r["failure_orbits"] if fields[t - 1]["real"]}
    )
    return records, dict(
        real_failures=real_failures,
        checked=len(rows),
        cases=[r for r in tested if r["failure_orbits"]],
        results_sha256=digest(tested),
        counts=sorted(counts.items()),
        fields=fields,
        independent=independent(list(polys)) if polys else {},
    )


def main():
    p = argparse.ArgumentParser()
    p.add_argument("archives", nargs="+", type=Path)
    p.add_argument("--indices", nargs="+", type=int)
    p.add_argument("--export", type=Path)
    args = p.parse_args()
    jobs = {}
    for folder in args.archives:
        if folder.is_file():
            items = json.loads(folder.read_bytes())
        else:
            items = [
                json.loads(f.read_bytes())
                for kind in ("*/channels.json", "*/wheel.json")
                for f in folder.glob(kind)
            ]
        for r in items:
            if r["index"] in jobs:
                assert r["all_currents"] == jobs[r["index"]]["all_currents"]
            jobs[r["index"]] = r
    out, summary = run([jobs[i] for i in sorted(args.indices or jobs)])
    if args.export:
        args.export.write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
