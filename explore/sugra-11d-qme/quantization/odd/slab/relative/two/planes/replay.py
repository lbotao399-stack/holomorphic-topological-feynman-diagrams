"""Check the strict vector bracket restricted to the three-plane."""

import argparse
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)


def rank_log(h, name):
    counts = Counter()
    gains = []
    sector = 0
    for row in (here / name).read_text().splitlines():
        v = row.split()
        if v[0] == "bracket":
            assert h == 8 and v == ["bracket", "8", "rank", "123376"]
            assert len(gains) == 7 and int(v[-1]) == sum(counts.values()) + gains[-1]
            continue
        if v[0] == "horizontal":
            assert h == 8 and sector == 20
            assert v[::2] == ["horizontal", "marks", "probes", "rank"]
            assert len(v[1]) == 9 and sum(map(int, v[1])) == 16
            assert int(v[3]) == 3 and int(v[5]) == 32 * (1 + len(gains))
            gains.append(int(v[7]))
            continue
        assert not gains and v[::2] == [
            "h",
            "r",
            "group",
            "fresh",
            "rank",
            "cumulative",
        ]
        assert int(v[1]) == h and int(v[3]) in {sector, sector + 10}
        sector = int(v[3])
        assert int(v[7]) >= 0 and int(v[9]) >= 0
        counts[sector] += int(v[9])
        assert counts[sector] == int(v[11])
    assert set(counts) == {0, 10, 20}
    assert gains == ([] if h == 7 else [24, 39, 39, 44, 44, 44, 45])
    return (counts[0], counts[10], counts[20], gains[-1] if gains else 0)


def check():
    schedule = set()
    for row in (here / "branch.table").read_text().splitlines():
        r, p, q, h, x, u, v, y, n = row.split()
        assert (r, q, v, y) == ("0", "0", "-", "-")
        assert 0 <= int(p) <= 2 and 7 <= int(h) <= 9 and int(n) > 0
        labels = x + u.replace("-", "")
        assert len(labels) == int(h) and len(x) + int(p) == int(h)
        assert sum(map(int, labels)) == 16 and "0" not in labels
        assert (x, u) not in schedule
        schedule.add((x, u))
    assert len(schedule) == 445
    incoming = rank_log(7, "incoming.log")
    outgoing = rank_log(8, "outgoing.log")
    assert incoming == (6407, 19328, 6431, 0) and outgoing == (13127, 61945, 48259, 45)
    assert sum(incoming) == 32166 and sum(outgoing) == 123376
    dims = (here.parent / "threechar.log").read_text().splitlines()
    assert "h 8 dimension 155542" in dims
    assert 155542 == sum(incoming) + sum(outgoing)
    print(
        "h 8 dimension 155542 incoming 32166 outgoing 123376 cohomology 0", flush=True
    )


def compare(exe, log, *args):
    result = subprocess.run(
        [exe, *args], cwd=here, env=env, check=True, stdout=subprocess.PIPE
    )
    if result.stdout != (here / log).read_bytes():
        raise RuntimeError("Rank transcript differs from " + log)
    print(log, "verified", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--check", action="store_true", help="Check transcripts and literal evaluations"
    )
    group.add_argument(
        "--incoming", action="store_true", help="Rebuild only the seven-slot test"
    )
    group.add_argument(
        "--outgoing", action="store_true", help="Rebuild only the eight-slot test"
    )
    args = parser.parse_args()
    check()
    blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
    with TemporaryDirectory() as tmp:

        def build(name):
            exe = Path(tmp) / name
            subprocess.run(
                [
                    os.environ.get("CXX", "c++"),
                    "-std=c++20",
                    "-O3",
                    "-Wall",
                    "-Wextra",
                    str(here / (name + ".cpp")),
                    *blas,
                    "-o",
                    exe,
                ],
                cwd=tmp,
                env=env,
                check=True,
            )
            return exe

        if not (args.incoming or args.outgoing):
            for name in ("trial", "gencheck"):
                compare(build(name), name + ".log")
        if not args.check:
            exe = build("solve")
            if not args.outgoing:
                compare(exe, "incoming.log", "7")
            if not args.incoming:
                compare(exe, "outgoing.log", "8")


if __name__ == "__main__":
    main()
