"""Euler contraction, diagonal evaluation and preceding marked ranks."""

import os
import shlex
import subprocess
import tempfile
from itertools import combinations
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
src = here.parent
fixed = run_path(str(here / "fixed.py"))
nine = run_path(str(src / "plane-nine" / "finite.py"))
Profile = nine["Profile"]


def matrix_rows():
    # The integral transfer is built over Q before reducing the columns.
    ops = []
    for q in range(1, 6):
        for k, entries in fixed["inter"](q).items():
            for t, terms in entries.items():
                for w, z in terms:
                    ops.append((k, t, z % 251, len(w), *w))
    return str(len(ops)) + "\n" + "".join(" ".join(map(str, v)) + "\n" for v in ops)


def ranks(profiles):
    with tempfile.TemporaryDirectory() as td:
        cpp = Path(td) / "ranks.cpp"
        exe = cpp.with_suffix("")
        core = (src / "plane-witt.cpp").read_text().split("int main()")[0]
        assert core.count("W = 44") == 1
        cpp.write_text(
            core.replace("W = 44", "W = 64") + (here / "ranks.cpp").read_text()
        )
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-std=c++20",
                "-O2",
                str(cpp),
                "-o",
                str(exe),
            ],
            check=True,
        )
        data = matrix_rows()
        for p in profiles:
            data += " ".join(map(str, [len(p.a), p.s, p.q, p.D, *p.a, *p.c])) + "\n"
        lines = subprocess.check_output([str(exe)], input=data, text=True).splitlines()
        return {
            p: tuple(map(int, line.split()))
            for p, line in zip(profiles, lines, strict=True)
        }


def auxiliary(p, D, q, s, mark):
    # Artificial center only to supply D and the tail shifts.
    m = p.m
    r = 1 + s + mark
    c = tuple(
        (m if mark else m + 1) if i == 0 and j > mark else int(mark and i == 1)
        for i, j in combinations(range(r), 2)
    )
    a = (D + sum(c) + r - 1 - 3 * mark,) + (3,) * mark + (0,) * s
    v = Profile(m, 1, s, q + 1 + m + r, mark, a, c)
    assert (v.q, v.D) == (q, D)
    return v


def checks(T, p):
    assert p.b == 1 and p.j == 10 and p.mark == 0 and p.q >= 2
    m, s, q, D = p.m, p.s, p.q, p.D
    assert m == 2 or (
        m == 3 and s == 0 and D == 40 and 39 not in fixed["x"]["gon"](q - 1)
    )
    if s > 1:
        yield "pole", auxiliary(p, D - s + 1, q, s - 1, 0)
    yield "kernel", auxiliary(p, D - m - s, q - 2, s + 1, 1)
    for w, mult in nine["profiles"](T, m, 10, s + 1, 1):
        assert mult > 0 and w.D >= 0
        yield "preceding", w


def cases():
    for T in range(35, 55):
        for m in (2, 3):
            for p, _ in nine["profiles"](T, m, 10):
                if p.b != 1:
                    continue
                if m == 2:
                    if p.s == 0 and p.D in (51, 57):
                        yield T, p
                    if p.s == 1 and 40 <= p.D <= 50:
                        yield T, p
                    if p.s == 2 and 37 <= p.D < 44:
                        yield T, p
                    if p.s == 3 and p.D < 37:
                        yield T, p
                if m == 3 and p.s == 0 and p.D == 40:
                    yield T, p


def main():
    J = list(cases())
    assert len(J) == 17
    profiles = sorted({w for T, p in J for _, w in checks(T, p)})
    results = ranks(profiles)
    for n, ri, ro in results.values():
        assert ri + ro == n
    print(
        "T m s q D then pole, kernel, preceding (count, largest middle dimension, total incoming and outgoing)"
    )
    for T, p in J:
        row = []
        for label in ("pole", "kernel", "preceding"):
            v = [results[w] for name, w in checks(T, p) if name == label]
            row.append(
                (
                    len(v),
                    max((n for n, i, o in v), default=0),
                    sum(i for n, i, o in v),
                    sum(o for n, i, o in v),
                )
            )
        print(T, p.m, p.s, p.q, p.D, *row)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
