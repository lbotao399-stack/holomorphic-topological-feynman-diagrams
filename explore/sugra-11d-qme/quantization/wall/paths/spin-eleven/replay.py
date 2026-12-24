"""Rebuild first-family bounds at determinant eleven and degree twenty-seven."""

import argparse
import sys
import tempfile
from collections import Counter
from contextlib import chdir, redirect_stdout
from io import StringIO
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent


def test(upper, base, h, s, targets):
    v = [upper(h, w, s) for w in sorted(targets)]
    kk, _mm = base
    sums = Counter()
    m_max = max(w[0] for w in targets) - min(w[-1] for w in kk[h])
    for m in range(1, m_max + 1):
        terms = {}
        for a in v:
            for w, n in a.terms(kk[h], m, 1).items():
                assert terms.setdefault(w, n) == n
        for w, n in sorted(terms.items()):
            b, c = upper.arrows(base, m, h, w, n)
            i, r = b.rank(), c.rank()
            assert i + r == n
            sums.update({"incoming": i, "middle": n, "outgoing": r})
    print("current", h, s, sums["incoming"], sums["middle"], sums["outgoing"])


def rebuild():
    sys.path.insert(0, str(here))
    import first

    assert first.path == here.parent

    import build
    from marked import basis

    upper = run_path(str(first.prepare.root / "odd" / "sextic" / "transport.py"))[
        "Labelled"
    ]
    with tempfile.TemporaryDirectory() as temp, chdir(temp):
        build.reconstruct()
        kk, mm = first.tr.modules()
        assert not first.tr.marked(
            kk, mm, 6, 11, lambda w: w[0] >= 10 and w[1:3] == (4, 4)
        )
        for (h, s), v in sorted(first.collect().items()):
            assert 0 <= h <= 3 and s >= 1
            a, b = min(sum(w) - 2 * s for w in v), max(sum(w) - 2 * s for w in v)
            print("possible", h, s, len(v), a, b)
            assert a > 0
            if h == 0:
                continue
            if h < 3 and s >= 4:
                assert all(min(w) > 0 for w in v)
                continue
            test(upper, (kk, mm), h, s, v)
            basis.cache_clear()


def check(log):
    count = 0
    for row in log.splitlines():
        z = row.split()
        if z[0] == "current":
            i, n, r = map(int, z[-3:])
            assert i + r == n
            count += n
        if z[0] == "marked":
            i, n, r, d = map(int, z[-4:])
            assert n == i + r == 600 and not d
    print("One-label multiplicities", count)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Check the recorded arithmetic only"
    )
    args = parser.parse_args()
    sys.argv = sys.argv[:1]
    saved = (here / "first.log").read_text()
    if not args.check:
        buf = StringIO()
        with redirect_stdout(buf):
            rebuild()
        assert buf.getvalue() == saved
    check(saved)
