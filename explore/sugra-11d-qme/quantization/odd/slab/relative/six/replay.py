"""Replay each rank certificate sequentially and use only the full dimension."""

from pathlib import Path
from subprocess import run
import sys

here = Path(__file__).resolve().parent


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    char = run(
        [sys.executable, "-IB", here.parent / "dimensions.py"],
        check=True,
        capture_output=True,
        text=True,
    )
    dims = [
        sum(
            int(n)
            for d, h, shape, n in map(str.split, char.stdout.splitlines())
            if d == "6" and int(h) == degree
        )
        for degree in (7, 8, 9)
    ]
    assert dims == [95353, 292135, 479139]
    ranks = [0, 0]
    for block in ("high", "three", "two"):
        proc = run(
            [sys.executable, "-IB", here / block / "replay.py"],
            check=True,
            stdout=-1,
            text=True,
        )
        assert proc.stdout == (here / block / "verify.log").read_text()
        for row in map(str.split, proc.stdout.splitlines()):
            if row[0] != "h":
                continue
            assert row[1] in ("7", "8")
            ranks[int(row[1]) - 7] += int(row[row.index("rank") + 1])
        print(block, "checked", flush=True)
    assert ranks == [80918, 211217] and sum(ranks) == dims[1]
    print(
        "degree 6 dimension",
        dims[1],
        "incoming",
        ranks[0],
        "outgoing",
        ranks[1],
        "deficit",
        dims[1] - sum(ranks),
    )


if __name__ == "__main__":
    verify()
