"""Degree-29 pure trace-kernel comparison at determinant twelve."""

import argparse
import sys
import tempfile
from contextlib import chdir, redirect_stdout
from io import StringIO
from pathlib import Path

here = Path(__file__).resolve().parent


def rebuild():
    sys.path.insert(0, str(here))
    import prepare

    assert prepare.here == here
    import build
    import paths
    import projected
    import transport

    with tempfile.TemporaryDirectory() as temp, chdir(temp):
        build.reconstruct()
        tests = transport.test()
        projected.compile_rows(Path(temp) / "rows.so")
        paths.test(tests)


def check(log):
    grades = {}
    supports = set()
    marked = 0
    for line in log.splitlines():
        z = line.split()
        if z[0] == "marked":
            a, b, c, d = map(int, z[-4:])
            assert a + c + d == b
            marked += b
        elif z[0] == "support":
            h, q, t, f, n = map(int, z[1:])
            assert h + q + 2 * t + 4 * f == 29 and n >= 0
            supports.add((h, t, f))
        elif z[0] == "total":
            q, i, n, r, s, t, u, l = map(int, z[1:])
            assert n == i + r + s + t + u + l and l == (q == 29)
            grades[q] = n
        elif z[0] == "creation":
            assert z[-1] == z[-2]
    assert supports == {
        (h, t, f)
        for h in range(9)
        for t in range(6)
        for f in range(3)
        if h + 2 * t + 4 * f <= 10
    }
    assert grades[29] == 5238 and grades[28] == 3625 and grades[27] == 1055
    print("Transport positions", len(supports))
    print("Marked vector multiplicity", marked)
    print("Rectangular dimensions", grades)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--check", action="store_true", help="Check the recorded arithmetic only"
    )
    args = p.parse_args()
    sys.argv = sys.argv[:1]
    saved = (here / "ranks.log").read_text()
    if not args.check:
        buf = StringIO()
        with redirect_stdout(buf):
            rebuild()
        assert buf.getvalue() == saved
    check(saved)
