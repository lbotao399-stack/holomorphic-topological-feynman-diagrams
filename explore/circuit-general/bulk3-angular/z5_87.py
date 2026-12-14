"""Direct pair response on 87, with sharp shared edge tests against 112."""

from argparse import ArgumentParser
from importlib import import_module
from itertools import combinations
from pathlib import Path
from flint import fmpq as Q, fmpq_mat as Matrix
import json
import sys
from z5_112 import jobs, g, read


def shared():
    sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "notes" / "reviews"))
    check = import_module("2026-12-13-z5-nonincident")
    a, r, _ = check.traits(87)
    b, s, _ = check.traits(112)
    assert a == b == (1, 0, 0) and r != s
    A, B, C = check.pair(87, 112)
    assert A == B == C
    separate = check.independent(87, 112)
    assert separate < C
    pad = {
        k
        for k in range(65536)
        if all(g.separate(i, {j for j in range(16) if k >> j & 1}) for i in (87, 112))
    }
    return {
        name: dict(plain=check.b.details(t), cut=check.b.details(t & pad))
        for name, t in (("common", C), ("separate", separate))
    }


def run(root):
    d = g.load(87)
    (pencil,) = g.pencil(d)
    assert d["checks"]["row_rank"] == 4
    assert g.vector(d["bare"])[3:] == [0, 0]
    ratio = Q(1676, 241815)
    high = []
    for j, e in enumerate(d["currents"]):
        h = [g.vector(r)[3:] for r in e]
        assert h[1:] == [[0, 0], [0, 0]]
        p, q = h[0]
        assert p == ratio * q
        if p:
            high.append(j)
    assert high == [10, 11, 12, 14, 15]
    S = (0, 1, 3, 7)
    dets = []
    for i, j in combinations(S, 2):
        u, v = pencil[i][:2]
        x, y = pencil[j][:2]
        dets.append((u * y - x * v).to_dict())
    columns = sorted(set().union(*dets))
    assert len(columns) == 6 and all(sum(e) == 2 for e in columns)
    det = Matrix([[v.get(k, 0) for k in columns] for v in dets]).det()
    assert det
    rec = [read(87, root, s) for s in jobs(87)]
    assert len({v["forests"] for v in rec}) == 1
    rows = [v.pop("integral") for v in rec]
    vals = [g.vector(v["channels"]) for v in rows]
    assert vals[2][3:] == [0, 0]
    c, p, z = [r[3] - ratio * r[4] for r in vals]
    assert c and p and not z
    slope = -c / (2 * p)
    assert slope == Q(638027, 486406)
    prior = json.loads(Path(__file__).with_name("z5_112.json").read_bytes())
    contrast = Matrix([[c, p], list(map(Q, prior["transverse"][:2]))]).det()
    assert contrast != 0 and slope != Q(prior["exceptional"])
    counts = [
        [sum(v[k] for v in block) for k in ("scalar_terms", "plane_rows")]
        for block in (d["integrals"], rows)
    ]
    return dict(
        index=87,
        basis=S,
        low_determinant=str(det),
        high=high,
        ratio=str(ratio),
        counts=counts,
        rows=rows,
        proof=rec[0],
        transverse=list(map(str, (c, p, z))),
        exceptional=str(slope),
        contrast=str(contrast),
        paired=shared(),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--worker", choices=("scalar", *jobs(87)))
    a = p.parse_args()
    if a.worker:
        import z5_squares
        from z5_blocked import blocked

        z5_squares.star = blocked
        z5_squares.main(87, a.root, a.worker, False)
    else:
        print(json.dumps(run(a.root), indent=1))
