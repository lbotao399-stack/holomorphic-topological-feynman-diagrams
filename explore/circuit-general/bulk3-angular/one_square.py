"""Test every exceptional first-current orbit from only one quadratic coefficient."""

import json, sys
from importlib import import_module
from pathlib import Path
from itertools import combinations
from flint import fmpq_mat as Matrix, fmpq_poly as P, fmpz_poly

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "notes/reviews"))
g = import_module("2026-12-13-z5-general")
m = g.m
new = (144, 95, 76)
prior = (82, 90, 96, 127)


def chart(i, discs):
    d = g.load(i)
    (Y,) = g.pencil(d)
    _, bases, _ = m.flats(Y)
    assert max(map(len, bases)) == 5
    S = next(v for v in bases.values() if len(v) == 5)
    X = [
        [p(0, 1, 0) * m.s + p(1, 0, 0) * m.x + p(0, 0, 1) * m.y for p in Y[j]]
        for j in S
    ]
    assert any(
        g.full([[v[j] for j in k] for v in X]) == 10 for k in combinations(range(4), 3)
    )
    F, h = g.isolate(X)
    if i == 82:
        assert F[0] == 0 and F[1] != 0 and h[0] == -1
        F = fmpz_poly(list(F)[1:])
    assert F.degree() == (9 if i == 82 else 10)
    f = P(F)
    y = h % f
    assert y.degree() > 1
    fields = dict(
        basis=S,
        degree=f.degree(),
        real=g.sturm(F),
        profiles=g.classify(F),
        digest=m.digest([list(map(str, p)) for p in (F, y)]),
    )
    discs.append(int(F.discriminant()))
    return d, S, f, y, fields


def certify(i, slots, discs):
    d, S, f, y, fields = chart(i, discs)
    n = f.degree()
    one = P([1])
    x = P([0, 1])
    direct = tuple(m.base.DATA[i]["edges"][15])
    assert direct in ((9, 10), (10, 11))
    labels = ("00", "01", "11") if direct == (10, 11) else ("00", "02", "22")
    u, v = (x, one) if direct == (10, 11) else (x, one + y)

    def current(j):
        return [
            sum(w * z for w, z in zip(t, (x, one, y)))
            for t in zip(*(g.vector(c) for c in d["currents"][j]))
        ]

    K = [P([p]) for p in g.vector(d["bare"])]
    for edges in combinations(S, 3):
        A = [K] + [current(j) for j in edges]
        L = [
            (-1) ** j * (m.cofactor([z[:j] + z[j + 1 :] for z in A]) % f)
            for j in range(5)
        ]
        if any(L):
            break
    assert any(L)
    assert all(
        not (sum(l * a for l, a in zip(L, r)) % f)
        for r in [K] + [current(j) for j in range(16)]
    )

    def vec(p):
        return [p[j] for j in range(n)]

    def expansion(w):
        return [vec(w * l % f) for l in L]

    assert Matrix(expansion(one)).rank() == 4
    shifts = [expansion(w) for w in (u * u, 2 * u * v, v * v)]
    assert Matrix(sum(shifts, [])).rank() == n - 1
    checks = []
    for j, label in enumerate(labels):
        if label not in slots:
            continue
        other = Matrix(sum(shifts[:j] + shifts[j + 1 :], []))
        known = Matrix([g.vector(slots[label])]) * Matrix(shifts[j])
        augmented = Matrix(other.tolist() + known.tolist())
        assert augmented.rank() == other.rank() + 1
        checks.append(
            dict(
                label=label,
                unresolved=other.rank(),
                augmented=augmented.rank(),
                digest=m.digest(list(map(str, known.entries()))),
            )
        )
    assert checks[0]["label"] == "00"
    return dict(index=i, **fields, edges=edges, rank=4, total=n - 1, checks=checks)


def read(i, root):
    folder = root / f"htfsq{i}"

    def get(n):
        return json.loads((folder / n).read_bytes())

    v = get("00.done.json")
    for slot in (("00", "01", "11") if i == 76 else ("00", "02", "22")):
        rec = get(slot + ".scalar.json")
        meta = get(slot + ".meta.json")
        assert rec["q"] == 9 and len(rec["terms"]) == meta["scalar_terms"]
        assert m.digest(rec) == meta["scalar_sha256"]
        if slot == "00":
            assert all(v[k] == z for k, z in meta.items())
    plane = get("00.plane.json")
    assert (
        len(plane) == v["plane_rows"] and m.digest(sorted(plane)) == v["plane_sha256"]
    )
    assert v["diagonal_terms"] == 0
    return dict(index=i, **get("forest.json"), integral=v)


def run(root):
    disc = []
    records = [read(i, root) for i in new]
    cases = [
        certify(r["index"], {"00": r["integral"]["channels"]}, disc) for r in records
    ]
    for i in prior:
        src = json.loads((HERE / f"squares_{i}.json").read_bytes())
        slots = {v["slot"]: v["channels"] for v in src["integrals"] if v["q"] == 9}
        assert len(slots) == 3
        cases.append(certify(i, slots, disc))
    return dict(records=records, cases=cases, sign_primes=g.products(disc))


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=1))
