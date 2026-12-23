"""Exact direct bracket exceptions and horizontal tests. See fifth.md."""

from itertools import combinations_with_replacement
from math import gcd
from pathlib import Path
from runpy import run_path
from subprocess import run
from tempfile import TemporaryDirectory
import sys

assert __debug__
here = Path(__file__).resolve().parent
paths = here.parent
pr = run_path(str(here / "passive.py"))["pr"]


def cases():
    shifts = {j: pr.shifts(j) for j in range(1, 7)}
    weights = [
        v[::-1]
        for v in combinations_with_replacement(range(-5, 10), 5)
        if sum(v) == 6 and sum(-x for x in v if x < 0) <= 5
    ]
    for w in sorted(weights) + [(2, 2, 1, 1, 1), (9, 1, -1, -1, -1)]:
        c = [pr.size(w, shifts[j], j) for j in shifts]
        if c[4] == 0:
            continue
        incoming = sum((-1) ** (3 - i) * c[i] for i in range(4))
        assert 0 <= incoming <= c[4]
        goal = min(c[4] - incoming, c[5])
        exact = w in [(6, 1, 1, 1, -3), (7, 1, 1, -1, -2), (2, 2, 1, 1, 1)]
        yield w, c, incoming, goal, exact


def rank(rows):
    piv = {}
    for r in rows:
        for j in range(len(r)):
            # The row changes at each pivot.
            x = r[j]
            if not x:
                continue
            if j not in piv:
                piv[j] = r
                break
            p = piv[j]
            r = [p[j] * u - x * v for u, v in zip(r, p)]
            g = gcd(*r)
            if g > 1:
                r = [a // g for a in r]
    return len(piv)


def direct(executable, data, prime):
    test = ""
    for w, c, i, g, a in data:
        test += " ".join(map(str, (*w, g, *(c[4:6] if a else (0, 0))))) + "\n"
    lines = iter(
        run(
            [executable], input=test, stdout=-1, text=True, check=True
        ).stdout.splitlines()
    )
    out = {}
    for w, c, i, g, a in data:
        if a:
            matrix = [list(map(int, next(lines).split())) for _ in range(c[5])]
            assert all(len(r) == c[4] for r in matrix)
            r = rank(matrix)
            assert r <= g
            print("Exact rank", *w, c[4], c[5], r)
        else:
            r = int(next(lines))
            assert r == g
        out[w] = (c[4], i, r, c[4] - i - r)
    assert next(lines, None) is None
    for e in (6, 7):
        rows = [v for w, v in out.items() if sum(w) == e]
        print(
            "Direct test prime, e, sectors, dimension, incoming, outgoing, cohomology",
            prime,
            e,
            len(rows),
            *map(sum, zip(*rows)),
        )
    return out


def replace(src, dest, edits):
    s = src.read_text()
    for a, b in edits:
        assert s.count(a) == 1
        s = s.replace(a, b)
    dest.write_text(s)


def frame(tmp):
    # Reuse the original operators without editing other tests.
    base = tmp / "coupled-nine"
    other = tmp / "eight-transport"
    for p in (base, other):
        p.mkdir()
    (tmp / "seven-transport").symlink_to(
        paths / "seven-transport", target_is_directory=True
    )
    replace(
        paths / "coupled-nine/five.hpp",
        base / "five.hpp",
        [("-w[0] + left * 2 < 2", "-w[0] + left * 2 < 0")],
    )
    replace(paths / "eight-transport/brackets.hpp", other / "brackets.hpp", [])
    replace(
        paths / "eight-transport/residual.hpp",
        other / "residual.hpp",
        [
            ("assert(m < 3400)", "assert(m < 4096)"),
            ("if (i == 1800)", "if (i == 1600 || i == 3200)"),
        ],
    )
    weights = here / "fifth-weights.py"
    print(
        run(
            [sys.executable, "-IB", weights, "check"], text=True, stdout=-1, check=True
        ).stdout,
        end="",
    )
    inp = run([sys.executable, "-IB", weights], text=True, stdout=-1, check=True).stdout
    for p in (1009, 1013):
        run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                f"-DPRIME={p}",
                "-I",
                base,
                here / "fifth-frame.cpp",
                "-o",
                tmp / "frame",
            ],
            check=True,
        )
        print(
            run([tmp / "frame"], input=inp, stdout=-1, text=True, check=True).stdout,
            end="",
        )


def brackets(tmp):
    data = list(cases())
    results = []
    for p in (1009, 1013):
        run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                f"-DPRIME={p}",
                here / "fifth-brackets.cpp",
                "-o",
                tmp / "brackets",
            ],
            check=True,
        )
        results.append(direct(tmp / "brackets", data, p))
    assert results[0] == results[1]
    print("Rows below are e, five passive rows, multiplicity")
    for e in (6, 7):
        types = {
            tuple(9 - x for x in w[::-1]): v[-1]
            for w, v in results[0].items()
            if sum(w) == e and v[-1]
        }
        print("e, types, multiplicity", e, len(types), sum(types.values()))
        for mu, z in sorted(types.items()):
            print(e, *mu, z)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        tmp = Path(folder)
        frame(tmp)
        brackets(tmp)
