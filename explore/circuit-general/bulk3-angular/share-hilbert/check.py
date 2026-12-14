"""Replay Hilbert coefficients and recover the original-slot tests."""

from argparse import ArgumentParser
from contextlib import nullcontext
from hashlib import sha256
from itertools import product
from math import prod, comb
from pathlib import Path
from tempfile import TemporaryDirectory
import json, subprocess
from flint import fmpz_mpoly_ctx, fmpz_mat
from generator import HERE, generate, ranks, primes
from ideal import solve, dimension
from control import point_check


def square():
    """Adjugate upper space and its first products, before reciprocity."""
    C = fmpz_mpoly_ctx.get(("m", "n", "p", "q"))
    m, n, p, q = C.gens()
    F = [[1 - m, m, -q], [1 - n, 0, -q], [0, 1 - p, p - q]]

    def adj(i, j):
        u, v = sorted({0, 1, 2} - {i})
        r, s = sorted({0, 1, 2} - {j})
        return (-1) ** (i + j) * (F[r][u] * F[s][v] - F[r][v] * F[s][u])

    G = [[adj(i, j) for i in range(3)] for j in range(3)]
    G.append([-sum(row[i] for row in G) for i in range(3)])
    result = []
    # det F is a common nonzero factor and does not affect either rank.
    for V in [[1], [1, m, n, p, q]]:
        rows = [(prod(x) * v).to_dict() for x in product(*G) for v in V]
        cols = sorted(set().union(*rows))
        A = fmpz_mat([[r.get(e, 0) for e in cols] for r in rows])
        result.append([A.nrows(), A.ncols(), A.rank()])
    assert result == [[81, 157, 47], [405, 317, 131]]
    return result


def encode(x):
    return json.dumps(x, separators=(",", ":")).encode("ascii")


def one(i, binary, archive):
    g = generate(i, binary)
    rows = g.pop("rows")
    record = encode(rows)
    if archive is not None:
        archive.write(record + b"\n")
    g["rows_sha256"] = sha256(record).hexdigest()
    g["checks"], g["sign"] = point_check(i, binary)
    g.update(solve(rows))
    assert g["d"] == g["num"][0] == ranks[i]
    if i in (289, 334):
        assert g["socle"] == [(3, 3, 3, 0, 2)]
        assert dimension(g["num"], 1) == 131
    else:
        assert not g["socle"]
    return g


def replay(archive):
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "sample"
        subprocess.run(
            [
                "g++",
                "-O2",
                "--param=ggc-min-expand=10",
                "--param=ggc-min-heapsize=2048",
                "-std=c++17",
                "-ftrapv",
                str(HERE / "sample.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        records = [one(i, exe, archive) for i in range(len(ranks))]
    assert len(records) == 410
    total = [
        sum(g["num"][i] for g in records if len(g["num"]) > i)
        for i in range(max(len(g["num"]) for g in records))
    ]
    converted = [
        sum((-1) ** j * comb(i, j) * v for i, v in enumerate(total))
        for j in range(len(total))
    ]
    assert converted == [410, 2795, 9841, 20372, 15336, -2]
    return dict(
        primes=primes,
        graphs=len(records),
        ranks=len(set(ranks)),
        series=len(set(r["num"] for r in records)),
        samples=sum(g["samples"] for g in records),
        max_relation_norm=max(g["norm"] for g in records),
        point_checks=sum(g["checks"] for g in records),
        pairs=sum(g["pairs"] for g in records),
        extra_leads={
            g["index"]: g["initial"] - g["d"] for g in records if g["initial"] > g["d"]
        },
        square=square(),
        numerator=total,
        reversed=converted,
        counts=[dimension(total, r) for r in range(8)],
        records=records,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--bases", type=Path, help="Write 410 optional polynomial bases as JSON lines."
    )
    args = parser.parse_args()
    with args.bases.open("wb") if args.bases else nullcontext() as archive:
        result = replay(archive)
    print(encode(result).decode("ascii"))
