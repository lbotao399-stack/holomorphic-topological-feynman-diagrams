"""Support and the last active-label test for the homogeneous tenth coefficient."""

import sys
from contextlib import chdir
from functools import cache
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

assert __debug__
root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "twelve"))
import prepare  # isort: skip  # noqa: F401

import algebra

algebra.P = int(sys.argv[1])
assert algebra.P in (1009, 1013)
import build
from hooks import horizontalstrip

import transport as tr

tr.dual = lambda w: tuple(10 - x for x in reversed(w))
H = tr.rows()
H[5].update({(14, -1, -1, -1, -2), (14, 1, -1, -1, -1)})


@cache
def shapes(n, width, rows=5):
    if rows == 0:
        return {()} if not n else set()
    return {
        (i, *a)
        for i in range(min(n, width) + 1)
        if n - i <= (rows - 1) * i
        for a in shapes(n - i, i, rows - 1)
    }


@cache
def targets(h, s, r, extra=False):
    if s + r == 0:
        if not extra:
            return {v for v in tr.targets(H, h, ()) if v[-1] >= 0}
        return {
            tr.dual(w)
            for j in (0, 3, 5)
            if j <= h
            for w in H[h - j]
            if not j and sum(w) != h and w[0] <= 10
        }
    last = 2 if s else 4
    return {
        u
        for w in (targets(h, s - 1, r, extra) if s else targets(h, 0, r - 1, extra))
        for u in tr.previous(w, last)
    }


def currents(Q):
    for r in range(Q // 4 + 1):
        for s in range((Q - 4 * r) // 2 + 1):
            yield s, r, Q - 2 * s - 4 * r


def lattice(Q, h):
    for s, r, q in currents(Q):
        if q < 11:
            continue
        M = shapes(q, q // 2) & targets(h, s, r)
        if not M:
            continue
        print("lattice", Q, h, s, r, q, len(M), min(w[0] for w in M))
        assert q <= 12 and min(w[0] for w in M) >= q - 8
        if q == 12:
            assert (Q, h, s, r) in ((20, 0, 4, 0), (20, 1, 4, 0), (18, 3, 3, 0))
            print(
                "extra",
                sorted(
                    M
                    & {
                        (6, 6, 0, 0, 0),
                        (4, 4, 2, 2, 0),
                        (4, 3, 3, 1, 1),
                        (4, 2, 2, 2, 2),
                    }
                ),
            )


def check():
    for Q, h in (
        (20, 0),
        (20, 1),
        (19, 0),
        (19, 1),
        (19, 2),
        (18, 2),
        (18, 3),
        (17, 3),
        (17, 4),
        (16, 4),
        (16, 5),
        (15, 5),
    ):
        lattice(Q, h)
    sections = {
        tuple(map(int, line.split(")")[0][1:].split(",")))
        for line in (root / "free-sections.log").read_text().splitlines()
        if line.startswith("(") and int(line.split()[-1])
    }
    fifth = set()
    for h in (3, 4, 5):
        for stage in ("H1", "H0", "torsion"):
            Q = 20 - h + int(stage != "H1")
            for s, r, q in currents(Q):
                if stage == "torsion":
                    if q % 2 == 0:
                        continue
                    for b in range(3):
                        a = (q - 1 - 5 * b) // 3
                        if a < 0 or 1 + 3 * a + 5 * b != q or (a + b) % 2 or a + b < 2:
                            continue
                        T = {
                            x
                            for y in targets(h, s, r)
                            for x in horizontalstrip(y)
                            if x != y
                        }
                        M = shapes(q - 1, a + b) & T
                        if M:
                            print(stage, h, s, r, q, a, b)
                            assert h == 4 and a + b == 2
                    continue
                if stage == "H1" and q <= 7:
                    continue
                if stage == "H0" and q < 9:
                    continue
                if q % 2 and q < 9:
                    continue
                width = (q - 3) // 2 if q % 2 else q // 2
                M = shapes(q, width) & targets(h, s, r)
                if stage == "H0" and q <= 10:
                    M &= sections
                if stage == "H1" and q == 8:
                    M = {w for w in M if w[0] < 4}
                if not M:
                    continue
                print(stage, h, s, r, q, len(M), min(w[0] for w in M))
                assert not M & targets(h, s, r, True)
                for linear in (3, 5):
                    if linear <= h and M & targets(h - linear, s, r):
                        assert s > 0 and r == 0 and width < 10
                        print("positive linear", linear, h - linear)
                if h == 5:
                    assert stage == "H0" and (q, s, r) == (10, 3, 0)
                    fifth.update(M)
                elif h == 3:
                    assert (q, s, r) in ((9, 4, 0), (10, 4, 0), (12, 3, 0))
                else:
                    assert (q, s, r) in ((8, 4, 0), (9, 4, 0), (10, 3, 0))
    assert fifth == {(4, 4, 1, 1, 0), (4, 4, 2, 0, 0)}
    print("last", sorted(fifth))
    return fifth


if __name__ == "__main__":
    W = check()
    test = run_path(str(root / "ten-grade.py"))
    with TemporaryDirectory() as tmp, chdir(tmp):
        build.reconstruct()
        kk, mm = tr.modules()
        for w in sorted(W):
            print("test", w)
            test["action"](kk, mm, (5, 10, 3, 0), {w})
