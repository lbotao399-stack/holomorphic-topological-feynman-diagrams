"""Borel–Weil–Bott ranks in degree three. The third term is a remainder."""

import sys
from collections import Counter
from pathlib import Path
from runpy import run_path
from subprocess import run

here = Path(__file__).resolve().parent
secondary = run_path(str(here.parent / "four/secondary.py"))
code = secondary["code"]


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    full = run(
        [sys.executable, "-IB", str(here.parent / "dimensions.py")],
        check=True,
        text=True,
        capture_output=True,
    )
    remainder = Counter()
    for line in full.stdout.splitlines():
        d, h, z, n = line.split()
        if d == "3" and h in ("7", "8", "9"):
            remainder[z] = int(n)

    rows = {}
    for (x, z, y), n in secondary["counts"](4, degree=3):
        assert not z
        h = len(x) + len(y)
        key = code(sorted(x + y))
        remainder[key] -= n
        assert remainder[key] >= 0
        rows[len(y), h, code(x), code(y)] = n
    for (r, h, x, y), n in sorted(rows.items()):
        print(3, r, h, x, y, n)
    totals = Counter()
    for (r, h, x, y), n in rows.items():
        totals[r, h] += n
    for z, n in sorted(remainder.items()):
        assert n >= 0
        if n:
            print("last", len(z), z, n)
            totals[3, len(z)] += n
    print("r h=7 h=8 h=9")
    for r in range(4):
        print(r, *(totals[r, h] for h in (7, 8, 9)))
    assert [totals[r, 8] for r in range(4)] == [689605, 1606232, 862378, 26537]


if __name__ == "__main__":
    main()
