"""First current tensors of historical bulk3 graphs via one or two stars."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import json, sys
from direct import (
    ChainCurrentPeriods,
    CurrentRelations,
    ROWS,
    SparseEngine,
    certify,
    digest,
    encoded,
    scalar,
)
from path_bare import SKEL, TARGETS, multiply, paired, save
from current_190 import combine, flat, packed, report, scale

HERE = Path(__file__).resolve().parent


def select(index):
    (ref,) = (
        r
        for r in json.loads((HERE / "path_bare.json").read_text())["rows"]
        if r["index"] == index
    )
    route = ref["route"].copy()
    target = route["core"]
    if index == 84:
        assert target == "V7_0" and route["centers"] == [0]
    elif index in (170, 178, 179, 180, 185):
        assert target == "V7_2" and route["centers"] in ([5], [2])
    else:
        assert target == "Z5" and route["centers"] in ([0, 4], [0, 5], [0, 7])
    route["edges"] = tuple(map(tuple, route["edges"]))
    TARGETS.setdefault(target, (target, False, SKEL[target]))
    return ref, route


def produce(index, folder, slots):
    ref, route = select(index)
    obj = SparseEngine(ROWS[index], tree=tuple(ref["tree"]))
    assert len(obj._bare) == ref["original"]["terms"]
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    reduction = scalar
    if index in (84, 170, 179, 180, 185):
        # Stream the larger star numerators one outside power at a time.
        from z5_squares import reduce as reduction
    for slot in [None] + slots:
        f, q = (
            (chain.base, 8) if slot is None else (chain.numerator(*divmod(slot, 3)), 9)
        )
        rec, steps = reduction(obj, route, f, q)
        rec["terms"].sort()
        if slot is None:
            assert digest(rec) == ref["scalar_sha256"]
            continue
        meta = dict(
            slot=slot,
            series_terms=len(f),
            steps=steps,
            denominator=rec["denominator"],
            scalar_terms=len(rec["terms"]),
            scalar_sha256=digest(rec),
        )
        for kind, data in [("scalar", rec), ("meta", meta)]:
            path = folder / f"{slot}.{kind}.json"
            if path.exists():
                assert json.loads(path.read_text()) == json.loads(json.dumps(data))
            else:
                save(path, data)
        report(slot, meta["series_terms"], meta["scalar_terms"])


def integrate(folder, slot):
    rec = json.loads((folder / f"{slot}.scalar.json").read_bytes())
    meta = json.loads((folder / f"{slot}.meta.json").read_bytes())
    assert rec["q"] == 9 and digest(rec) == meta["scalar_sha256"]
    path = folder / f"{slot}.plane.json"
    if path.exists():
        plane = json.loads(path.read_bytes())
        assert digest(plane) == (folder / f"{slot}.plane.sha256").read_text()
    else:
        if rec["target"] in ("V7_0", "V7_2"):
            reflected, groups = paired.aggregate(rec)
            report(slot, "groups", len(groups))
            sums = paired.sum_products(9, reflected, groups, rec["denominator"])
            plane = list(paired.rows(*sums))
        else:
            groups = multiply.aggregate(rec)
            report(slot, "groups", len(groups))
            plane = list(
                multiply.rows(*multiply.sum_products(9, groups, rec["denominator"]))
            )
        (folder / f"{slot}.plane.sha256").write_text(digest(plane))
        save(path, plane)
    report(slot, "plane", len(plane))
    from z5_split import reduced
    from integrate_z5 import integrate

    meta.update(plane_rows=len(plane), plane_sha256=digest(sorted(plane)))
    meta["channels"] = integrate(reduced(plane), receipt=meta)

    assert meta["diagonal_terms"] == 0
    report(slot, meta["channels"])
    save(folder / f"{slot}.done.json", meta)


def tensor(index, entries, rel):
    ref, route = select(index)
    K = {k: Q(v) for k, v in ref["channels"].items()}
    free = {r["slot"]: {k: Q(v) for k, v in r["channels"].items()} for r in entries}
    if ROWS[index]["edges"][15] == [8, 9]:
        free[45] = combine((1, free[46]), (Q(3, 8), K))
    elif ROWS[index]["edges"][15] == [9, 10]:
        free[47] = combine((1, free[46]), (-Q(3, 8), K))
    else:
        assert ROWS[index]["edges"][15] == [10, 11]
        free[47] = scale(Q(3, 8), K)
    currents = rel.reconstruct(K, free)
    return dict(
        index=index,
        route=route,
        tree=ref["tree"],
        original=ref["original"],
        bare=encoded(K),
        integrals=entries,
        rank=rel.rank,
        equations=len(rel.rows),
        automorphisms=len(rel.automorphisms),
        currents=packed(currents),
        checks=certify(flat(currents)),
    )


def main(index, folder, stop, worker):
    if worker is not None:
        integrate(folder, worker)
        return
    ref, route = select(index)
    rel = CurrentRelations(ROWS[index])
    assert rel.free[-1] == 47 and len(rel.free) == (8 if index in (129, 150) else 15)
    missing = 45 if index == 170 else 47
    assert missing in rel.free
    slots = [j for j in rel.free if j != missing]
    folder.mkdir(exist_ok=True, parents=True)
    produce(index, folder, slots)
    if stop:
        return
    entries = []
    for slot in slots:
        f = folder / f"{slot}.done.json"
        if not f.exists():
            run(
                [
                    sys.executable,
                    "-B",
                    __file__,
                    str(index),
                    "--archive",
                    str(folder),
                    "--worker",
                    str(slot),
                ],
                check=True,
            )
        value = json.loads(f.read_bytes())
        meta = json.loads((folder / f"{slot}.meta.json").read_bytes())
        assert all(value[k] == v for k, v in meta.items())
        assert (
            digest(sorted(json.loads((folder / f"{slot}.plane.json").read_bytes())))
            == value["plane_sha256"]
        )
        entries.append(value)
    print(json.dumps(tensor(index, entries, rel), indent=1))


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument(
        "index",
        type=int,
        choices=[
            69,
            70,
            71,
            73,
            74,
            75,
            76,
            82,
            84,
            90,
            95,
            96,
            117,
            127,
            129,
            144,
            150,
            170,
            178,
            179,
            180,
            185,
        ],
    )
    p.add_argument("--archive", type=Path)
    p.add_argument("--scalar-only", action="store_true")
    p.add_argument("--worker", type=int, help="evaluate one slot in a prepared archive")
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        main(args.index, args.archive or Path(tmp), args.scalar_only, args.worker)
