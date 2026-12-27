"""Ranks of the preceding two-label complex, with strict degree three."""

import os, sys, subprocess, time
from collections import Counter
from functools import cache
from pathlib import Path

here = Path(__file__).resolve().parent
base = here.parent
sys.path.insert(0, str(base))
from cup import f, one, compile_cup

assert __debug__


def rows(filename):
    path = here / filename
    for line in path.read_text().splitlines()[1:]:
        yield tuple(map(int, line.split()))


def groups(A):
    return f["candidates"]([mu for mu, v in A.items() if v], 0, 9, 12)


def ensure():
    if not (base / "compact1009").exists() or not (base / "compact.cpp").exists():
        subprocess.run(
            [sys.executable, "-B", "compact.py", "1009"], cwd=base, check=True
        )


def worker():
    ensure()
    return subprocess.Popen(
        [str(base / "compact1009")],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True,
    )


@cache
def prev():
    G = f["candidates"](f["PREVIOUS"][3], 0, -5, 8)
    low = list(rows("low.tsv"))
    assert len(low) == len(G) == 281 and {r[:3] for r in low} == set(G)
    A = {}
    for i, j, k, S, d, x, y, r in low:
        w = i, j, k
        assert max(G[w]) <= S <= sum(w) + 1 and d - x - y == r
        assert not r or S == sum(w) + 1
        A[w] = r
    extra = {r[1:4]: r[-1] for r in rows("../first9.tsv") if r[0] == 3 and r[-1]}
    assert extra == {(9, -2, -3): 2}
    A.update(extra)
    return A


def check_low():
    prev()
    with worker() as w:
        for i, j, k, S, d, x, y, r in rows("low.tsv"):
            got = f["check"](w, (i, j, k), 3, 2, S)
            assert got == (d, x, y, r), ((i, j, k), S, got)
        w.stdin.close()
    print("two-label first parts through eight", len(list(rows("low.tsv"))), flush=True)


def check_cup():
    ensure()
    if not (base / "cup1009").exists():
        subprocess.run(
            [
                sys.executable,
                "-B",
                "-c",
                "from cup import compile_cup;compile_cup(1009)",
            ],
            cwd=base,
            check=True,
        )
    with (
        worker() as p,
        subprocess.Popen(
            [str(base / "cup1009")],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            text=True,
        ) as q,
    ):
        for w, v in sorted(prev().items()):
            if v and sum(w) == 5:
                assert one((p, q), 3, 2, w) == 0
        p.stdin.close()
        q.stdin.close()


if __name__ == "__main__":
    check_low()
