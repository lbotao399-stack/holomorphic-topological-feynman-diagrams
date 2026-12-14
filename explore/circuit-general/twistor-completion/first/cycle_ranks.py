"""Classify restricted cycle subspaces for the historical first tensors."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json, sys

from flint import fmpz_poly as Polynomial, nmod_poly
from sympy import primerange

from wheel_rank import HERE, Q, Z, coefficient_rows, complete, inputs, ranker
from readers import cubic, prime
from level_one import private_factors

sys.path.insert(0, str(HERE.parents[1] / "bulk3-angular"))
from z5_general import minors, primitive, algebra

PRIME = 2147483647
NINE = ((2, 3, 4, 7, 10, 11, 12, 14, 15), (2, 4, 5, 7, 10, 11, 12, 14, 15))


def cases(level, archive, core):
    table = json.loads((HERE.parent / "kernels.json").read_text())
    indices = [
        r["index"]
        for r in table
        if r["classification"] == f"R{level}"
        and any(map(Q, r["channels"].values()))
        and (not core or r["core"] == core)
    ]
    records = []
    if level == 1:
        for row in json.loads((HERE / "first.json").read_text()):
            records.append(dict(row, weights=[0, 3]))
    if archive:
        records.extend(json.loads(f.read_text()) for f in archive.glob("*/wheel.json"))
    else:
        names = {
            1: ["wheels", "wheel_r14"],
            2: ["wheels", "wheel_r24", "wheel_r25"],
            3: ["wheels", "prior", "wheel_r35"],
        }
        for name in names[level]:
            if core and name.startswith("wheel_r") and name[-1] != core[-1]:
                continue
            records.extend(json.loads((HERE / (name + ".json")).read_text()))
    rows = sorted(
        [r for r in records if r["index"] in indices], key=lambda r: r["index"]
    )
    assert len(set(r["index"] for r in rows)) == len(rows) > 0
    if not archive:
        assert [r["index"] for r in rows] == indices
        assert len(rows) == (
            {(2, "W4"): 114, (2, "W5"): 53}[level, core]
            if core
            else [0, 196, 167, 61][level]
        )
    return table, rows


def flats(C, d):
    # Take the first basis for each distinct d-dimensional row space.
    # Compare the exact rational spaces via normalized integer rref.
    simple = []
    keys = set()
    for e, v in enumerate(C):
        w = tuple(v) if next(x for x in v if x) > 0 else tuple(-x for x in v)
        if w not in keys:
            simple.append(e)
            keys.add(w)
    seen = set()
    for T in combinations(simple, d):
        m, den, r = Z([C[e] for e in T]).rref()
        if r < d:
            continue
        key = tuple(int(x) for x in m.entries()) + (int(den),)
        if den < 0:
            key = tuple(-u for u in key)
        if key in seen:
            continue
        seen.add(key)
        yield T


def sextic(rows):
    forms = [primitive(w) for w in minors(rows, 3, 3)]
    result = algebra(forms, 3)
    P = result["polynomial"]
    tests = {}
    for p in primerange(2, 1000):
        g = nmod_poly([v % p for v in P], p)
        D = tuple(sorted(h.degree() for h, e in g.factor()[1] if e == 1))
        if sum(D) != 6:
            continue
        if D == (6,):
            tests.setdefault("all", p)
        if D == (1, 5):
            tests.setdefault("long", p)
        if D in ((1, 2, 3), (1, 1, 1, 1, 2)):
            tests.setdefault("two", p)
        if len(tests) == 3:
            break
    assert len(tests) == 3
    return Polynomial(P), result["real"], tests


def graph(rec, legend, case):
    i = rec["index"]
    d, _, J = coefficient_rows(rec, legend)
    g = complete.SeriesReduction(*case)
    C = [list(w) for w in zip(*g.C)]
    assert all(x.denominator == 1 for r in g.y0 for x in r)
    F = [w + list(map(int, v)) for w, v in zip(C, g.y0)]
    E = [[v for row in zip(*r) for v in row] for r in J]
    # A common change of basis for cycles transfers every row relation.
    assert Z([u + v for u, v in zip(C, E)]).rank() == 5
    for T in NINE:
        rank = Z([C[e] for e in T]).rank()
        assert rank >= d + 2 and Z([F[e] for e in T]).rank() == rank + 3
        if d == 1:
            assert Z([E[e] for e in T]).rank() == 3
    test = ranker(J, PRIME)
    out = []
    failures = []
    extra = []
    for T in flats(C, d + 2):
        det = test(T)
        out.append((T, det))
        if not det:
            assert d == 1 and Z([E[e] for e in T]).rank() == 2
            failures.append(T)
    if failures:
        for T in flats(C, 4):
            assert Z([E[e] for e in T]).rank() == 3
    fields = []
    discs = []
    counts = Counter()
    if d > 1:
        for T in flats(C, d + 1):
            if d == 2:
                f = cubic(E, T)
                assert f and f[0] and f[-1]
                q = Polynomial(f)
                proof = prime(f)
                if not proof:
                    factors = sorted((h.degree(), m) for h, m in q.factor()[1])
                    assert factors in [[(1, 1), (2, 1)], [(3, 1)]]
                    if len(factors) > 1:
                        extra.append(T)
                        continue
                real = 3 if q.discriminant() > 0 else 1
            else:
                q, real, proof = sextic([E[e] for e in T])
            counts[real] += 1
            fields.append((T, [hex(int(z)) for z in q], real, proof))
            discs.append(q.discriminant())
    key = sha256(json.dumps((out, fields), sort_keys=True).encode()).hexdigest()
    return (
        dict(
            index=i,
            top=len(out),
            failures=failures,
            reducible=extra,
            real=dict(sorted(counts.items())),
            sha256=key,
        ),
        discs,
    )


def run(level, archive, core):
    legends, rows = cases(level, archive, core)
    G = inputs()
    outputs = []
    D = []
    count = Counter()
    for r in rows:
        i = r["index"]
        x, y = graph(r, legends[i], G[i])
        outputs.append(x)
        count.update(x["real"])
        D.extend(y)
    info = dict(
        level=level,
        graphs=len(outputs),
        top=sum(x["top"] for x in outputs),
        failures=sum(len(x["failures"]) for x in outputs),
        reducible=sum(len(x["reducible"]) for x in outputs),
        real=dict(sorted(count.items())),
    )
    if D:
        private = private_factors(D)
        info["discriminants"] = len(D)
        info["private_sha256"] = sha256(
            json.dumps([hex(v) for v in private]).encode()
        ).hexdigest()
    return dict(**info, rows=outputs)


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("level", type=int, choices=(1, 2, 3))
    p.add_argument("--archive", type=Path, help="check a partial wheel archive")
    p.add_argument(
        "--core", choices=("W4", "W5"), help="restrict level two to one wheel"
    )
    args = p.parse_args()
    assert not args.core or args.level == 2
    print(json.dumps(run(args.level, args.archive, args.core), indent=1))
