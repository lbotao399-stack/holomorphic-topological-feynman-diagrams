"""Rebuild the second-family spinor tests. Run with -IB."""

import argparse
import sys
import tempfile
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path

here = Path(__file__).resolve().parent


def rebuild():
    sys.path.insert(0, str(here))
    import action
    import moves
    import secondary_bounds

    with tempfile.TemporaryDirectory() as temp:
        action.compile_rows(Path(temp) / "rows.so")
        groups = secondary_bounds.boundaries()
        for h, m, s in reversed(groups):
            moves.test(h, m, s)
        moves.creation()


def check(log):
    sums = {}
    supports = set()
    ends = []
    assert log.startswith("negative 105\n")
    for row in log.splitlines():
        z = row.split()
        if z[0] == "support":
            supports.add(tuple(map(int, z[1:4])))
        if z[0] == "ranks":
            h, m, s, i, d, o, a = map(int, z[1:])
            assert d == i + o + a and a == int((h, m, s) == (0, 1, 0))
            sums[h, m, s] = d
        if z[0] == "creation":
            assert z[-2] == z[-1]
            ends.append(int(z[-1]))
    assert len(sums) == 15 and sums[0, 1, 0] == 57423
    assert set(sums) == supports and sum(sums.values()) == 88370
    assert sorted(ends) == [0] * 5 + [1, 2, 4]
    print("Rectangular multiplicities", sum(sums.values()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Check the recorded arithmetic only"
    )
    args = parser.parse_args()
    sys.argv = sys.argv[:1]
    saved = (here / "second.log").read_text()
    if not args.check:
        buf = StringIO()
        with redirect_stdout(buf):
            rebuild()
        assert buf.getvalue() == saved
    check(saved)
