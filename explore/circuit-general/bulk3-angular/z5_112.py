"""Graph 112. Polarization on the direct edge and the remaining line."""

from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
from flint import fmpq as Q
import json
from one_square import g, Matrix, m


def jobs(i):
    direct = tuple(m.base.DATA[i]["edges"][15])
    if direct == (9, 10):
        return ("00", "02", "22")
    assert direct in ((8, 9), (10, 11))
    return ("11", "12", "22") if direct == (8, 9) else ("00", "01", "11")


def read(i, root, slot=None):
    folder = root / f"htfsq{i}"

    def get(name):
        return json.loads((folder / name).read_bytes())

    slot = slot or jobs(i)[0]
    assert slot in jobs(i)
    D = get(f"{slot}.done.json")
    for name in jobs(i):
        rec = get(f"{name}.scalar.json")
        meta = get(f"{name}.meta.json")
        assert rec["q"] == 9 and m.digest(rec) == meta["scalar_sha256"]
        assert len(rec["terms"]) == meta["scalar_terms"]
        if name == slot:
            assert all(D[k] == v for k, v in meta.items())
    assert D["diagonal_terms"] == 0
    plane = get(f"{slot}.plane.json")
    assert (
        len(plane) == D["plane_rows"] and m.digest(sorted(plane)) == D["plane_sha256"]
    )
    return dict(index=i, **get("forest.json"), integral=D)


def run(root):
    d = g.load(112)
    (pencil,) = g.pencil(d)
    assert d["checks"]["row_rank"] == 4
    assert g.vector(d["bare"])[3:] == [0, 0]
    ratio = Q(-9724, 1131165)
    high = []
    for j, e in enumerate(d["currents"]):
        h = [g.vector(r)[3:] for r in e]
        assert h[1:] == [[0, 0], [0, 0]]
        p, q = h[0]
        assert p == ratio * q
        if p:
            high.append(j)
    assert high == [10, 11, 13, 14, 15]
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
    rec = [read(112, root, s) for s in jobs(112)]
    vals = [g.vector(v["integral"]["channels"]) for v in rec]
    assert vals[2][3:] == [0, 0]
    c, d0, z = [r[3] - ratio * r[4] for r in vals]
    assert c and d0 and not z
    slope = -c / (2 * d0)
    assert slope == Q(1572727, 1133462)
    assert c + 2 * slope * d0 == 0
    assert len({v["forests"] for v in rec}) == 1
    return dict(
        index=112,
        basis=S,
        low_determinant=str(det),
        high=high,
        ratio=str(ratio),
        rows=[v.pop("integral") for v in rec],
        proof=rec[0],
        transverse=list(map(str, (c, d0, z))),
        exceptional=str(slope),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("--worker", choices=("scalar", *jobs(112)))
    a = p.parse_args()
    if a.worker:
        import z5_squares
        from z5_blocked import blocked

        z5_squares.star = blocked
        z5_squares.main(112, a.root, a.worker, False)
    else:
        print(json.dumps(run(a.root), indent=1))
