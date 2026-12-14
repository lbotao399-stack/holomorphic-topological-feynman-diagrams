"""A first current of graph 358 at level eight by electrical polarization."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from pathlib import Path
import json
import sys
import resource
import time

from calculate import check, digest, layout, seeds, save, prepare, path, finish, blocks
from cascade import batches

start = time.monotonic()


def report(*args):
    print(
        round(time.monotonic() - start, 2),
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        *args,
        file=sys.stderr,
        flush=True,
    )


def rows(record, chart, proof):
    shifts = []
    for x, y, s in [
        (7, 6, 1),
        (7, 9, 1),
        (7, 4, -1),
        (7, 11, -1),
        (11, 9, 1),
        (11, 8, -1),
        (11, 11, -1),
    ]:
        records = [
            {**record, "terms": []},
            {
                **record,
                "terms": [],
                "core_edges": record["core_edges"][:y] + record["core_edges"][y + 1 :],
            },
        ]
        for u, v in record["terms"]:
            alpha = u.copy()
            if x == y:
                factor = 8 - u[x]
            else:
                factor = max(1, 7 - u[y])
                alpha[x] -= 1
                alpha[y] += 1
            deleted = int(alpha[y] == 8)
            if deleted:
                del alpha[y]
            records[deleted]["terms"].append((alpha, v * factor * s))
        shifts.append([x, y, s, len(records[0]["terms"]), len(records[1]["terms"])])
        for rec in records:
            yield from seeds(rec, chart)
    proof["shifts"] = shifts


def checkpoint(source, archive):
    row, rec = json.loads(source.read_text())
    index = row["index"]
    check(
        index == 358
        and row["scalar_sha256"] == digest(rec)
        and len(rec["terms"]) == 25800,
        "Bare input",
    )
    check(
        rec["core_edges"]
        == [
            [1, 2],
            [1, 3],
            [1, 4],
            [1, 5],
            [2, 3],
            [2, 4],
            [2, 5],
            [2, 7],
            [3, 5],
            [3, 7],
            [4, 7],
            [5, 7],
        ],
        "Edge order",
    )
    check(
        row["scalar_sha256"]
        == json.loads(Path(__file__).with_name("358.json").read_bytes())[
            "scalar_sha256"
        ],
        "Archived scalar digest",
    )
    check(
        row["route"]["centers"] == [0, 6]
        and all(u[5] == u[8] == 7 for u, v in rec["terms"]),
        "Stars and dipole edges",
    )
    chart = layout(rec["core_edges"], 0)
    proof = dict(
        index=358,
        slot=41,
        scalar_sha256=row["scalar_sha256"],
        denominator=rec["denominator"] * 112,
        placement=0,
        anchors=chart[0],
        spectator=chart[1],
        pair=chart[2:],
    )
    terms = Counter()
    for z, w in rows(rec, chart, proof):
        terms[z] += 5 * w
    check(all(blocks.valid(*z) for z in terms), "Pair and triple cuts")
    proof["shapes"] = len(terms)
    for z in list(terms):
        if not terms[z]:
            del terms[z]
    proof["collected"] = len(terms)
    report("Collected", len(terms))
    code = sha256()
    handle = archive / "358.terms.jsonl"
    tmp = handle.with_suffix(".tmp")
    with tmp.open("wb") as out:
        count = 0
        for key, w in batches(terms.items(), proof):
            count += 1
            raw = (json.dumps([*key, str(w)], separators=(",", ":")) + "\n").encode()
            out.write(raw)
            code.update(raw)
            if count % 100000 == 0:
                report("Terminal", count)
    tmp.replace(handle)
    proof.update(terminal_terms=count, terminal_sha256=code.hexdigest())
    save(archive / "358.reduced.json", proof)
    return proof


def tensor(proof):
    from fractions import Fraction as F

    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    from direct import ROWS, CurrentRelations, certify, encoded

    ref = json.loads(Path(__file__).with_name("358.json").read_bytes())
    check(proof["scalar_sha256"] == ref["scalar_sha256"], "Archived input")
    row = ROWS[358]
    check(
        [row["edges"][j] for j in (8, 12, 13, 14, 15)]
        == [[3, 10], [5, 11], [6, 7], [8, 9], [10, 11]],
        "Ordered segments",
    )
    rel = CurrentRelations(row)
    check(rel.free == [41, 47], "Two free entries")
    K = {k: F(v) for k, v in ref["channels"].items()}
    A = {k: F(v) for k, v in proof["channels"].items()}
    free = {41: A, 47: {k: F(3, 8) * v for k, v in K.items()}}
    table = rel.reconstruct(K, free)
    check(
        table[14][0] == {k: F(3, 16) * v for k, v in K.items()}
        and table[14][1] == {k: -F(3, 16) * v for k, v in K.items()}
        and not table[14][2],
        "Independent dipole and vanished cross term",
    )
    return dict(
        bare=encoded(K),
        currents=[[encoded(x) for x in line] for line in table],
        checks=certify([x for line in table for x in line]),
        rank=rel.rank,
        equations=len(rel.rows),
        automorphisms=len(rel.automorphisms),
    )


if __name__ == "__main__":
    arg = ArgumentParser(description=__doc__)
    arg.add_argument("scalar", type=Path)
    arg.add_argument("--archive", type=Path, required=True)
    arg.add_argument("--resume", choices=["reduced", "prepared"])
    arg.add_argument("--stop", choices=["reduced", "prepared"])
    args = arg.parse_args()
    arc = args.archive
    arc.mkdir(parents=True, exist_ok=True)
    if args.resume:
        proof = json.loads((arc / f"358.{args.resume}.json").read_bytes())
        check(
            proof["slot"] == 41
            and proof["scalar_sha256"]
            == digest(json.loads(args.scalar.read_text())[1]),
            "Prior state",
        )
    else:
        proof = checkpoint(args.scalar, arc)
    report("Reduced", proof["terminal_terms"])
    if args.stop == "reduced":
        sys.exit(0)
    if args.resume != "prepared":
        blocks.rows.cache_clear()
        blocks.factor.cache_clear()
        proof = prepare(proof, arc)
    report("Prepared", proof["sectors"])
    if args.stop == "prepared":
        sys.exit(0)
    proof = finish(proof, arc, *path(proof, arc, fast=True), use_summed=True)
    report("Finished", proof["channels"])
    proof["tensor"] = tensor(proof)
    print(json.dumps(proof, sort_keys=True, indent=1))
