"""Read the complete scalar archives independently and test 11- and 12-power packing."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import json, sys, struct

from verify_20261213_bulk3_angular import BULK, check, digest

sys.path.insert(0, str(BULK / "wagner"))
import streamed


def seed(edges, p, coefficient, order):
    """Fill all 21 distances from the six-vertex graph by the balance equations."""
    check(len(order) == 6, "Vertex count")
    weights = [[0] * 7 for _ in range(7)]
    gamma = 1
    for (u, v), a in zip(edges, p, strict=True):
        i, j = order.index(u), order.index(v)
        weights[i][j] = weights[j][i] = 8 - a
        gamma *= factorial(7 - a)
    for j in range(6):
        weights[6][j] = weights[j][6] = 16 - sum(weights[j])
    check(all(sum(x) == 16 and max(x) < 8 for x in weights), "Balances")

    def four(j):
        return tuple(weights[j][k] for k in (0, 1, 2, 6))

    cols = tuple(weights[i][j] for i, j in combinations((0, 1, 2, 6), 2))
    return (four(3), four(4), four(5), cols, weights[3][4]), coefficient * gamma


def failures(meta, chart):
    width = len(meta["core_edges"])

    def pack(n, w=-5):
        return json.dumps([[[1] * n, w]], separators=(",", ":")).encode()

    good = pack(width)
    for value in (
        pack(width - 1),
        pack(width + 1),
        good.replace(b"1", b"0", 1),
        good.replace(b"1", b"8", 1),
        good[:-1],
        good + b",",
        pack(width, 2**63),
        pack(width, -(2**63) - 1),
    ):
        try:
            streamed.distribute(value, meta, chart)
        except (ArithmeticError, struct.error):
            continue
        raise ArithmeticError("Malformed list accepted")
    for w in (-(2**63), 2**63 - 1):
        (buf,) = streamed.distribute(pack(width, w), meta, chart).values()
        check(list(streamed.expand(buf)) == [((1,) * width, w)], "Signed limit")


def inspect(source, index, placement):
    filename = source / f"{index}.scalar.json"
    row, rec = json.loads(filename.read_bytes())
    row2, meta, raw = streamed.load(filename)
    edges = meta["core_edges"]
    check(
        row == row2
        and digest(rec) == row["scalar_sha256"]
        and meta == dict(rec, terms=[]),
        "Metadata",
    )
    check(row["index"] == index and ((len(edges) == 11) == (index == 383)), "Input")
    chart = streamed.calculate.layout(edges, placement)
    hubs, t, x, y = chart
    order = (*hubs, x, y, t)
    check(
        set(order) == set(sum(edges, [])) and len(order) == len(set(order)),
        "Vertex orders",
    )
    failures(meta, chart)
    bins = streamed.distribute(raw, meta, chart)
    check(streamed.shape.size == 20, "Record size")
    # Compare to the JSON parser in input order. No dictionary keyed by powers
    # could establish that repeated keys stayed in their correct positions.
    iterators = {key: streamed.expand(buf) for key, buf in bins.items()}
    seeds = {
        key: streamed.calculate.seeds(dict(meta, terms=streamed.expand(buf)), chart)
        for key, buf in bins.items()
    }
    counters = Counter()
    for powers, coefficient in rec["terms"]:
        expected = seed(edges, powers, coefficient, order)
        key = tuple(sorted(expected[0][2]))
        check(next(iterators[key]) == (tuple(powers), coefficient), "Round trip")
        check(expected == next(seeds[key]), "Position charge or gamma factor")
        counters[key] += 1
    check(
        all(next(it, None) is None for it in (*iterators.values(), *seeds.values())),
        "Excess records",
    )
    check(
        sum(counters.values()) == row["scalar_terms"] and set(bins) == set(counters),
        "Counts",
    )
    return dict(
        index=index,
        placement=placement,
        edges=len(edges),
        order=order,
        rows=len(rec["terms"]),
        source=digest(rec),
        bins=[[k, counters[k], sha256(v).hexdigest()] for k, v in sorted(bins.items())],
    )


if __name__ == "__main__":
    print(
        json.dumps(
            [
                inspect(Path(sys.argv[1]), i, k)
                for i, k in ((368, 0), (383, 0), (383, 1))
            ],
            indent=1,
            sort_keys=True,
        )
    )
