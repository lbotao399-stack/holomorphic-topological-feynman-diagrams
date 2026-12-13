"""Compute a signed two-center period from the original scalar archive."""

from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import json
import sys

import networkx as nx
from flint import fmpq as Q

import blocks
from blocks import check
import terminal
import endpoint_ext
from integrate_z5 import integrate


def digest(data):
    return sha256(
        json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def layout(edges, number):
    graph = nx.Graph(edges)
    check(len(graph) == 6 and len(edges) == graph.number_of_edges(), "Terminal shape")
    for hubs in combinations(graph, 3):
        remaining = graph.copy()
        remaining.remove_nodes_from(hubs)
        only, x, y = sorted(remaining, key=remaining.degree.__getitem__)
        if (
            remaining.number_of_edges() != 1
            or min(graph.degree(x), graph.degree(y)) < 4
        ):
            continue
        if number == 0:
            return hubs, only, x, y
        number -= 1
    raise ValueError("Missing placement")


def seeds(rec, chart):
    """Four complete anchor lists. The fourth anchor is initially infinity."""
    hubs, t, x, y = chart
    edges = rec["core_edges"]
    check(rec["q"] == 8 and rec["denominator"] > 0, "Scalar level")
    for alpha, value in rec["terms"]:
        check(len(alpha) == len(edges) and min(alpha) > 0 and max(alpha) < 8, "Powers")
        p = {tuple(sorted(e)): 8 - u for u, e in zip(alpha, edges)}
        check(sum(p.values()) == 40, "Position degree")

        def edge(i, j):
            return p.get(tuple(sorted((i, j))), 0)

        h = edge(x, y)

        def charges(point):
            v = tuple(edge(point, i) for i in hubs)
            return v + (16 - sum(v) - (h if point != t else 0),)

        a, b, c = map(charges, (x, y, t))
        d = tuple(
            (
                edge(hubs[i], hubs[j])
                if j != 3
                else 16
                - a[i]
                - b[i]
                - c[i]
                - sum(edge(hubs[i], r) for r in hubs if r != hubs[i])
            )
            for i, j in blocks.pairs
        )
        yield (a, b, c, d, h), int(value) * prod(factorial(k - 1) for k in p.values())


def save(path, data):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    tmp.replace(path)


def checkpoint(source, archive, number, cascade=False):
    row, rec = json.loads(source.read_text())
    index = row["index"]
    check(row["scalar_sha256"] == digest(rec), "Source digest")
    check(row["scalar_terms"] == len(rec["terms"]), "Source count")
    chart = layout(rec["core_edges"], max(number, 0))
    proof = dict(
        index=index,
        scalar_sha256=row["scalar_sha256"],
        scalar_terms=row["scalar_terms"],
        placement=number,
        anchors=chart[0],
        spectator=chart[1],
        pair=chart[2:],
        denominator=rec["denominator"],
    )
    if number == -1:
        from partition import allocations
        from cascade import batches

        for name in ("anchors", "spectator", "pair"):
            del proof[name]
        targets = batches(allocations(rec, proof), proof)
    elif cascade or len(rec["core_edges"]) == 12:
        from cascade import batches

        targets = batches(seeds(rec, chart), proof)
    else:
        targets = blocks.reduce(seeds(rec, chart), proof).items()
    handle = archive / f"{index}.terms.jsonl"
    tmp = handle.with_suffix(".tmp")
    code = sha256()
    with tmp.open("wb") as out:
        count = 0
        for key, w in targets:
            count += 1
            raw = (json.dumps([*key, str(w)], separators=(",", ":")) + "\n").encode()
            out.write(raw)
            code.update(raw)
    tmp.replace(handle)
    proof.update(terminal_terms=count, terminal_sha256=code.hexdigest())
    save(archive / f"{index}.reduced.json", proof)
    return proof


def prepare(proof, archive):
    index = proof["index"]
    den = proof["denominator"]
    code = sha256()
    total = terminal.Total()
    with (archive / f"{index}.terms.jsonl").open("rb") as handle:
        for line in handle:
            code.update(line)
            a, b, c, d, h, w = json.loads(line)
            z = tuple(a), tuple(b), tuple(c), tuple(d), h
            check(blocks.valid(*z), "Terminal cuts")
            total.add(z, Q(w))
    check(proof["terminal_sha256"] == code.hexdigest(), "Terminal digest")
    check(proof["terminal_terms"] == sum(total.census.values()), "Terminal count")
    pairs = [[h, a, b, str(v / den)] for (h, a, b), v in total.paths.items() if v]
    save(archive / f"{index}.path.json", pairs)
    proof.update(
        sectors=dict(total.census),
        endpoint_terms=len(pairs),
        endpoint_sha256=digest(pairs),
        two_point={k: str(v / den) for k, v in total.direct.items() if v},
    )
    total.paths.clear()
    products = total.plane(den)
    save(archive / f"{index}.products.json", products)
    proof.update(product_rows=len(products), products_sha256=digest(sorted(products)))
    save(archive / f"{index}.prepared.json", proof)
    return proof


def path(proof, archive, fast=False):
    index = proof["index"]
    pairs = json.loads((archive / f"{index}.path.json").read_text())
    check(digest(pairs) == proof["endpoint_sha256"], "Endpoint digest")
    weights = {(h, tuple(a), tuple(b)): Q(c) for h, a, b, c in pairs}
    check(len(weights) == len(pairs), "Repeated pair")
    details = {}
    if fast:
        import symmetric

        plane = endpoint_ext.plane(weights, details, aggregate=symmetric.plane)
    else:
        plane = endpoint_ext.plane(weights, details)
    return plane, details


def finish(proof, archive, plane, details, use_summed=False):
    index = proof["index"]
    products = json.loads((archive / f"{index}.products.json").read_text())
    check(digest(sorted(products)) == proof["products_sha256"], "Product digest")
    proof.update(
        endpoint_rows=len(plane),
        endpoint_plane_sha256=digest(sorted(plane)),
        endpoint=details,
    )
    plane = products + plane
    save(archive / f"{index}.plane.json", plane)
    receipt = {}
    if use_summed or "cascade" in proof:
        from summed import evaluate

        value = evaluate(plane, receipt)
    else:
        value = integrate(plane, tangent=True, receipt=receipt)
    check(receipt["diagonal_terms"] == 0, "Residual diagonal")
    answer = Counter({k: Q(v) for k, v in value.items()})
    answer.update({k: Q(v) for k, v in proof["two_point"].items()})
    proof.update(
        plane_rows=len(plane),
        plane_sha256=digest(sorted(plane)),
        integral=receipt,
        plane_channels=value,
        channels={k: str(v) for k, v in sorted(answer.items()) if v},
    )
    save(archive / f"{index}.wagner.json", proof)
    return proof


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("scalar", type=Path)
    p.add_argument(
        "--archive",
        type=Path,
        help="Write scratch intermediates here, by default beside the scalar source",
    )
    p.add_argument(
        "--placement",
        type=int,
        default=0,
        choices=(-1, 0, 1),
        help="Zero-based anchor choice, or -1 for the eleven-edge termwise partition",
    )
    p.add_argument(
        "--stop",
        choices=("reduced", "prepared"),
        help="End after a verified intermediate",
    )
    p.add_argument(
        "--resume",
        choices=("reduced", "prepared"),
        help="Use an existing intermediate, checking its digest",
    )
    p.add_argument(
        "--cascade",
        action="store_true",
        help="Use the three-pass reduction on 11 edges as well (automatic on 12 edges)",
    )
    p.add_argument(
        "--summed",
        action="store_true",
        help="Collect rational poles over a common denominator (automatic with the cascade)",
    )
    p.add_argument(
        "--fast",
        action="store_true",
        help="Multiply in squared distances and use the common-denominator collector",
    )
    args = p.parse_args()
    arc = args.archive or args.scalar.parent
    arc.mkdir(parents=True, exist_ok=True)
    if args.resume:
        row, rec = json.loads(args.scalar.read_text())
        proof = json.loads((arc / f"{row['index']}.{args.resume}.json").read_text())
        check(
            proof["index"] == row["index"] and proof["placement"] == args.placement,
            "Resume placement",
        )
        check(
            proof["scalar_sha256"] == row["scalar_sha256"] == digest(rec),
            "Resume input",
        )
        del row, rec
    else:
        proof = checkpoint(args.scalar, arc, args.placement, args.cascade)
    print(
        "Reduced", proof["index"], proof["terminal_terms"], file=sys.stderr, flush=True
    )
    if args.stop == "reduced":
        return
    if args.resume != "prepared":
        blocks.rows.cache_clear()
        blocks.factor.cache_clear()
        proof = prepare(proof, arc)
    print("Prepared", proof["index"], proof["sectors"], file=sys.stderr, flush=True)
    if args.stop == "prepared":
        return
    proof = finish(
        proof,
        arc,
        *path(proof, arc, fast=args.fast),
        use_summed=args.summed or args.fast,
    )
    print(json.dumps(proof, sort_keys=True, indent=1))


if __name__ == "__main__":
    main()
