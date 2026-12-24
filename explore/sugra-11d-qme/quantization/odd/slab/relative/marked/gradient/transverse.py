"""Single-transverse gradient and balanced integration, over F_17."""

import argparse
import os
import shutil
import subprocess
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
bracket = here.parent / "bracket"
env = dict(
    os.environ,
    VECLIB_MAXIMUM_THREADS="1",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
)
blas = ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
native_archive = "1cc3bd15a70c6f1b38532e3b79fb11ae4f0f932fbb858085e4de976d65ad4b39"


def rank(rows):
    pivots = {}
    for raw in rows:
        row = list(raw)
        for j in range(len(row)):
            a = row[j]
            if not a:
                continue
            if j not in pivots:
                pivots[j] = [c * pow(a, -1, 17) % 17 for c in row]
                break
            row = [(x - a * y) % 17 for x, y in zip(row, pivots[j], strict=True)]
    return len(pivots)


def dimensions(path):
    dims = Counter()
    for line in path.read_text().splitlines():
        r, p, q, h, x, u, v, y, n = line.split()
        assert int(h) == len((x + u + v + y).replace("-", ""))
        dims[int(h), int(r + p + q)] += int(n)
    return dims


def check():
    m4, m5 = (dimensions(bracket / name / "branch.table") for name in ["m4", "m5"])
    exterior = dimensions(here / "exterior.table")
    vertical = dimensions(here / "vertical.table")
    for h, full, active, inside, outside in [
        (7, 57262, 19499, 16564, 2935),
        (8, 465380, 92590, 81278, 11312),
    ]:
        assert sum(v for (degree, _), v in m4.items() if degree == h) == full
        assert m4[h, 10] == active and exterior[h, 10] == inside
        assert vertical[h, 0] == outside == active - inside
    assert vertical[6, 0] == 276
    seen = sum(
        int(row[-1])
        for row in (
            line.split() for line in (here / "vertical.table").read_text().splitlines()
        )
        if row[3] == "7" and row[4].startswith("1")
    )
    assert seen == 2851 and seen - 271 == 2580
    data = (here / "surviving.log").read_text().splitlines()
    m, n = map(int, data[0].split())
    rows = [list(map(int, line.split())) for line in data[1:]]
    assert (m, n) == (83, 170) and len(rows) == m
    assert all(len(row) == n and min(row) >= 0 and max(row) < 17 for row in rows)
    assert rank(rows) == m
    transcript = (here / "transverse.log").read_text().splitlines()
    assert transcript[0] == "checked 222 nonzero 121 vertical 32"
    current = [line for line in transcript if line.startswith("h ")]
    assert current == (bracket / "m4" / "outgoing.log").read_text().splitlines()[:17]
    gain = [int(line.split()[2]) for line in transcript if line.startswith("gradient ")]
    assert gain == [0] * 6 + [46, 46, 48] + [87] * 7 and n - m == gain[-1]
    assert (here / "vertical.log").read_text().splitlines() == [
        "h 7 total 16564 / 16564",
        "h 8 total 81278 / 81278",
        "vertical 2935 11312 projected 2851 rank 271",
        "low 3 rows 2656 boundary 2580 extra 3",
    ]
    incoming = [
        line
        for line in (bracket / "m5" / "incoming.log").read_text().splitlines()
        if line.startswith("h 8 r 10 ")
    ]
    outgoing = (bracket / "m5" / "pure10.log").read_text().splitlines()
    assert (
        int(incoming[-1].split()[-1]) == 13488
        and int(outgoing[-1].split()[-1]) == 19539
    )
    assert m5[9, 10] == 33117 == 13488 + 19539 + gain[-1] + 2583 - 2580
    print("010 scalar residual", 33117 - 13488 - 19539 - gain[-1] - 3, flush=True)


def compile_test(tmp, name):
    exe = tmp / name
    source = (bracket if name == "pure10" else here) / (name + ".cpp")
    flags = ["-DSCALARJET"] if name == "pure10" else []
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-Wall",
            "-Wextra",
            "-O3",
            *flags,
            str(source),
            *blas,
            "-o",
            str(exe),
        ],
        check=True,
        cwd=tmp,
        env=env,
    )
    return exe


def run(exe, cwd, *args):
    out = subprocess.check_output(
        [str(exe), *map(str, args)], cwd=cwd, text=True, env=env
    )
    print(out, end="", flush=True)
    return out


def get_archive(tmp, archive):
    if archive:
        if sha256(archive.read_bytes()).hexdigest() != native_archive:
            raise ValueError(
                "Different archive. Omit --archive to rebuild from the scalar inputs."
            )
        return archive.resolve()
    for name in ["branch.table", "incoming.log"]:
        shutil.copyfile(bracket / "m5" / name, tmp / name)
    log = run(compile_test(tmp, "pure10"), tmp)
    if log != (bracket / "m5" / "pure10.log").read_text():
        raise RuntimeError("Different pure scalar ranks")
    return tmp / "kernel10.bin"


def replay(tmp, args):
    mode = args.only
    if mode == "exterior" or not mode:
        shutil.copyfile(here / "exterior.table", tmp / "branch.table")
        text = run(compile_test(tmp, "exterior"), tmp)
        if text.splitlines() != (here / "vertical.log").read_text().splitlines()[:2]:
            raise RuntimeError("Different ranks for wedges without the test vector")
        if mode:
            return
    archive = get_archive(tmp, args.archive)
    if mode in ["literal", "gradient"] or not mode:
        exe = compile_test(tmp, "transverse")
        expected = (here / "transverse.log").read_text()
        out = run(exe, bracket / "m4", archive, tmp / "unused", 0)
        if not expected.startswith(out):
            raise RuntimeError("Different literal gradient test")
        if mode == "literal":
            return
        out += run(exe, bracket / "m4", archive, tmp / "surviving", 16)
        if (
            out != expected
            or (tmp / "surviving").read_bytes() != (here / "surviving.log").read_bytes()
        ):
            raise RuntimeError("Different gradient ranks or surviving coordinates")
    if mode == "vertical" or not mode:
        shutil.copyfile(here / "vertical.table", tmp / "branch.table")
        text = run(compile_test(tmp, "vertical"), tmp, archive, here / "surviving.log")
        if text.splitlines() != (here / "vertical.log").read_text().splitlines()[2:]:
            raise RuntimeError("Different vertical integration ranks")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Check recorded arithmetic only."
    )
    parser.add_argument(
        "--only", choices=["exterior", "literal", "gradient", "vertical"]
    )
    parser.add_argument(
        "--archive", type=Path, help="Use a matching native pure10 archive."
    )
    args = parser.parse_args()
    check()
    if not args.check:
        with TemporaryDirectory() as directory:
            replay(Path(directory), args)
