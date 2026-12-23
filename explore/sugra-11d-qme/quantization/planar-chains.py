"""Relative planar cohomology by the translation row and conserving waves."""

import os
import runpy
import subprocess
import sys
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
PLANAR = HERE.parent / "further-twist" / "coherence" / "translations"
dimensions = runpy.run_path(str(PLANAR / "verify.py"))["dimensions"]


def build(directory, name, large=False):
    exe = Path(directory) / (name + ("-large" if large else ""))
    cmd = [os.environ.get("CXX", "c++"), "-std=c++20", "-O3", "-ffp-contract=off"]
    if large:
        cmd.append("-DPLANAR_LARGE_FIELD")
    cmd.extend([str(HERE / (name + ".cpp")), "-o", str(exe)])
    if name == "planar-chains":
        cmd.extend(
            ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
        )
    subprocess.run(cmd, check=True)
    return exe


def evaluate(exe, *args):
    raw = subprocess.check_output([str(exe), *map(str, args)], text=True).strip()
    print(raw, flush=True)
    fields = raw.split()
    return dict(zip(fields[::2], map(int, fields[1::2]), strict=True))


def integrated(weight):
    a, b, c = [dimensions(weight, i) for i in range(3)]
    columns = c - b
    middle = Counter()
    for n in range(max(c) + 3):
        middle[n] = columns[n] - (b[n - 1] - a[n - 1]) + a[n - 2]
        assert 0 <= middle[n] <= columns[n]
    assert min(+middle) >= 5 and max(+middle) == max(c)
    assert sum((-1) ** n * d for n, d in c.items()) == sum(
        (-1) ** n * d for n, d in middle.items()
    )
    return columns, +middle


def check(waves, chains, weight):
    columns, middle = integrated(weight)
    last = max(middle) if weight in (26, 28, 30) else 8
    out = Counter()
    for n in range(5, 9):
        goal = middle[n] - out[n]
        if not goal:
            continue
        report = evaluate(waves, n - 2, weight, middle[n], goal, 8563)
        assert (report["weight"], report["h"], report["mod"], report["target"]) == (
            weight,
            n - 2,
            61 if weight >= 38 else 31,
            goal,
        )
        out[n + 1] = report["target"]
    for n in range(10, last + 1):
        report = evaluate(chains, weight, n)
        assert (report["weight"], report["degree"], report["columns"]) == (
            weight,
            n,
            columns[n],
        )
        out[n] = report["rank"] - columns[n] + middle[n]
        assert 0 <= out[n] <= min(middle[n], middle[n - 1])
    for n in range(5, last + 1):
        remaining = middle[n] - out[n] - out[n + 1]
        print(
            "degree",
            n,
            "integrated",
            middle[n],
            "out",
            out[n],
            "in",
            out[n + 1],
            "remaining",
            remaining,
        )
        assert remaining == int((weight, n) in ((28, 11), (30, 12)))
    if last == max(middle):
        chi = sum((-1) ** n * d for n, d in middle.items())
        assert chi == int(weight == 30) - int(weight == 28)
        print("weight", weight, "Euler", chi, "all degrees checked", flush=True)
    else:
        print("weight", weight, "exact through", last, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "2")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    with TemporaryDirectory() as tmp:
        if sys.argv[1:] == ["--higher"]:
            waves = build(tmp, "planar-waves")
            for weight in (34, 36):
                check(waves, None, weight)
        elif sys.argv[1:] == ["--large"]:
            large = build(tmp, "planar-waves", large=True)
            for weight in (40, 44, 48):
                check(large, None, weight)
        elif sys.argv[1:] == ["--later"]:
            large = build(tmp, "planar-waves", large=True)
            for weight in (52, 56, 60):
                check(large, None, weight)
        elif sys.argv[1:] == ["--eighteen"]:
            large = build(tmp, "planar-waves", large=True)
            check(large, None, 64)
        elif len(sys.argv) == 1:
            waves = build(tmp, "planar-waves")
            chains = build(tmp, "planar-chains")
            for weight in (26, 28, 30, 32):
                check(waves, chains, weight)
        else:
            raise SystemExit(
                "usage: planar-chains.py [--higher | --large | --later | --eighteen]"
            )
