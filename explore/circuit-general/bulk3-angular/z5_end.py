"""Two-star transfers with a direct dipole or all free slots."""

from argparse import ArgumentParser
from fractions import Fraction
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import json, sys

from z5_first import (
    ChainCurrentPeriods,
    CurrentRelations,
    ROWS,
    SparseEngine,
    certify,
    combine,
    digest,
    encoded,
    flat,
    integrate,
    packed,
    report,
    scale,
    select,
)
from z5_squares import reduce, record


def preparation(index):
    rel = CurrentRelations(ROWS[index])
    A, B = ROWS[index]["edges"][15]
    if A < 8:
        assert all(i < 8 for i, j in ROWS[index]["edges"])
        return rel, None, list(rel.free)
    assert (A, B) in ((8, 9), (9, 10), (10, 11))
    missing = 45 if A == 8 else 47
    assert missing in rel.free
    return rel, missing, [j for j in rel.free if j != missing]


def generate(index, folder, slots):
    ref, route = select(index)
    obj = SparseEngine(ROWS[index], tree=tuple(ref["tree"]))
    assert len(obj._bare) == ref["original"]["terms"]
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    from z5_blocked import current

    coefficient = (
        (lambda i, j: current(chain, i, j)) if index == 111 else chain.numerator
    )
    for s in [None] + slots:
        if s is not None and (folder / f"{s}.meta.json").is_file():
            continue
        f = chain.base if s is None else coefficient(*divmod(s, 3))
        rec, steps = reduce(obj, route, f, 8 if s is None else 9)
        if s is None:
            assert digest(rec) == ref["scalar_sha256"]
            del rec, steps, f
            continue
        meta = dict(
            slot=s,
            series_terms=len(f),
            steps=steps,
            denominator=rec["denominator"],
            scalar_terms=len(rec["terms"]),
            scalar_sha256=digest(rec),
        )
        record(folder / f"{s}.scalar.json", rec)
        record(folder / f"{s}.meta.json", meta)
        report(index, s, len(f), len(rec["terms"]))
        del rec, steps, f


def collect(index, folder):
    ref, route = select(index)
    rel, missing, slots = preparation(index)

    def get(k):
        return json.loads((folder / k).read_bytes())

    entries = []
    for slot in slots:
        v = get(f"{slot}.done.json")
        meta = get(f"{slot}.meta.json")
        assert v["slot"] == slot and all(v[k] == t for k, t in meta.items())
        assert digest(get(f"{slot}.scalar.json")) == v["scalar_sha256"]
        assert digest(sorted(get(f"{slot}.plane.json"))) == v["plane_sha256"]
        assert v["diagonal_terms"] == 0
        entries.append(v)

    def decode(t):
        return {k: Fraction(v) for k, v in t.items()}

    K = decode(ref["channels"])
    free = {v["slot"]: decode(v["channels"]) for v in entries}
    if missing == 45:
        free[45] = combine((1, free[46]), (Fraction(3, 8), K))
    elif missing == 47:
        if ROWS[index]["edges"][15][0] == 9:
            free[47] = combine((1, free[46]), (Fraction(-3, 8), K))
        else:
            free[47] = scale(Fraction(3, 8), K)
    currents = rel.reconstruct(K, free)
    rel.check(K, currents)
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


def main(i, folder, worker):
    folder.mkdir(parents=True, exist_ok=True)
    _, _, slots = preparation(i)
    if worker == "scalar":
        generate(i, folder, slots)
    elif worker:
        assert int(worker) in slots
        integrate(folder, int(worker))
    else:

        def call(job):
            run(
                [
                    sys.executable,
                    "-B",
                    __file__,
                    str(i),
                    "--archive",
                    str(folder),
                    "--worker",
                    str(job),
                ],
                check=True,
            )

        call("scalar")
        for slot in slots:
            if not (folder / f"{slot}.done.json").exists():
                call(slot)
        print(json.dumps(collect(i, folder), indent=1))


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "index", type=int, choices=[87, 111, 112, 116, 146, 149, 151, 156, 157]
    )
    p.add_argument("--archive", type=Path)
    p.add_argument("--worker")
    args = p.parse_args()
    if args.index not in (156, 157):
        import z5_squares
        from z5_blocked import blocked

        z5_squares.star = blocked
    with TemporaryDirectory() as temp:
        main(args.index, args.archive or Path(temp), args.worker)
