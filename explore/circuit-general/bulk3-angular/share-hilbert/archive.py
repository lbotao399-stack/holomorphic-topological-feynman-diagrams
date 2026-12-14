"""Verify the 410 certified polynomial bases or regenerate their gzip archive."""

from argparse import ArgumentParser
from gzip import GzipFile
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

HERE = Path(__file__).resolve().parent


def verify(file, records):
    count = 0
    for line, record in zip(file, records, strict=True):
        assert record["index"] == count
        count += 1
        assert (
            line.endswith(b"\n")
            and sha256(line[:-1]).hexdigest() == record["rows_sha256"]
        )
        rows = json.loads(line)
        assert len(rows) == record["d"]
        pivots = [row[0][0] for row in rows]
        assert pivots == sorted(set(pivots))
        for row in rows:
            columns = [j for j, v in row]
            assert columns == sorted(set(columns))
            assert all(0 <= j < 555 for j in columns)
            assert not set(columns[1:]).intersection(pivots)
            coeffs = [v for j, v in row]
            assert all(type(v) is int and v for v in coeffs)
            assert coeffs[0] > 0 and gcd(*coeffs) == 1
    assert count == 410


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = ArgumentParser(description=__doc__)
    p.add_argument(
        "--input", type=Path, help="Optional JSON lines file emitted by check.py."
    )
    p.add_argument("archive", type=Path, nargs="?", default=HERE / "bases.jsonl.gz")
    args = p.parse_args()
    records = json.loads((HERE / "checks.json").read_bytes())["records"]
    if args.input:
        raw = args.input.read_bytes()
        verify(raw.splitlines(keepends=True), records)
        with args.archive.open("wb") as out, GzipFile(
            filename="", mode="wb", fileobj=out, compresslevel=9, mtime=0
        ) as pack:
            pack.write(raw)
    with args.archive.open("rb") as f:
        assert f.read(10) == bytes.fromhex("1f8b08000000000002ff")
    with GzipFile(filename=args.archive, mode="rb") as f:
        verify(f, records)
    print(
        "Verified 410 bases with",
        sum(g["d"] for g in records),
        "primitive polynomial rows.",
    )
