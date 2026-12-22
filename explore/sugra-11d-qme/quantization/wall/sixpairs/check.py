"""Two-row multiplicities on ordinary types of height at most eight."""

import os
import sys
from pathlib import Path

here = Path(__file__).resolve().parent
root = Path(os.environ.get("WALL_ROOT", here.parent)).resolve()
sys.path.insert(0, str(root / "kernel"))
import characters as k


def cases(shape, n):
    return {
        k.label(s): t
        for s, t in k.char(lambda p: k.extra(shape, p), n).items()
        if len(s) <= 8
    }


def previous(slots):
    data = {}
    for f in ("h1/columns.txt", "cyclic19/columns.txt", "two18/grid.txt"):
        for row in (root / f).read_text().splitlines():
            m, name, copies, *cols = row.split()
            if int(m) == slots and sum(int(c, 36) for c in name) == 18:
                t = int(copies)
                assert t == data.setdefault(name, t)
                assert len(cols) == t + (7 if "grid" in f else 0)
    return data


def check(slots, shape, file):
    current = {}
    for row in (here / file).read_text().splitlines():
        data = row.split()
        if slots == 14:
            assert int(data.pop(0)) == slots
        name, copies, *_ = data
        t = int(copies)
        assert name not in current and len(data) == 9 + t
        current[name] = t
    for n in ([14, 15, 16] if slots == 12 else []) + [18]:
        expected = cases(shape, n)
        new = expected.copy()
        if n == 18:
            for s, t in previous(slots).items():
                assert new.pop(s) == t
        for s, t in new.items():
            assert current.pop(s) == t
        print(
            slots,
            "slots at",
            n,
            "types",
            len(expected),
            "copies",
            sum(expected.values()),
            "new",
            len(new),
            sum(new.values()),
        )
    assert not current


assert __debug__
check(12, (6, 6), "columns.txt")
check(14, (10, 4), "short.txt")
