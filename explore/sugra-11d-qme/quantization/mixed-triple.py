"""The triple-frame component. Check the ideal at top z degree 17-b."""

import os
import subprocess
from collections import defaultdict
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
prior = run_path(str(here / "mixed-fourth-count.py"))
systems = prior["g"]["systems"]
possible = prior["possible"]
test = prior["test"]
lift = prior["lift"]


def positions(n):
    tags = set()
    offsets = set()
    cases = defaultdict(set)
    for b in range(n + 1):
        for tag, w, (a, s, _, parent) in systems(n, b, 17 - b):
            tags.add(tag)
            offsets.add((b, tag, w))
            if len(tag[1]) == 4:
                assert tag == (0, (1,) * 4, (2,) * 4, ())
                assert n == 5 and a == 1 and s == 4 and parent == (0,)
                degrees = {6}
            else:
                degrees = possible(tag)
            for degree in degrees:
                m = degree - w
                if m >= 18:
                    cases[m, b].add(a)
    print(
        "N, position systems, assignments, pairs",
        n,
        len(tags),
        len(offsets),
        len(cases),
    )
    print("m b possible quotient counts")
    for (m, b), values in sorted(cases.items()):
        print(m, b, *sorted(values))
    return cases


def finite(exe, witness, cases):
    print("N m b d maxa mode middle outgoing incoming remaining")
    lifted = 0
    for (m, b), values in sorted(cases.items()):
        d = 17 - b
        r = max(values)
        assert 1 <= r <= 2 and m <= 27 and b <= 1
        total, _, inc, h = test(exe, (5, m, b, d, r, 1))
        if not h:
            continue
        size, out, _, _ = test(exe, (5, m, b, d, r, 0))
        subprocess.run(
            [str(exe), str(witness)],
            input=f"5 {m} {b} {d} {r} 2 0\n",
            text=True,
            check=True,
        )
        width, rank = lift(witness)
        assert size + width == total and size - out - inc + rank == 0
        lifted += 1
    print("Pairs using exact quotient cocycles", lifted)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required.")
    assert not positions(4)
    cases = positions(5)
    assert len(cases) == 15
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "rank"
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                str(here / "mixed-fourth-count.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        finite(exe, Path(tmp) / "witness", cases)
