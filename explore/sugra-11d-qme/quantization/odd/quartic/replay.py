"""Replay the four-form proof, or just check its transcript arithmetic."""

import argparse
import os
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

base = Path(__file__).resolve().parent


def log(name):
    return (base / f"{name}.log").read_text()


def rows(name, label=""):
    for line in log(name).splitlines():
        parts = line.split()
        if label:
            if parts[0] != label:
                continue
            parts = parts[1:]
        yield tuple(map(int, parts))


def arithmetic():
    # Dimensions in the quotient, using both exact and modular runs.
    k = {j: (nt, d, maps) for j, nt, _, d, maps in rows("bracket", "K")}
    assert [(j, nt, maps) for j, (nt, _, maps) in k.items()] == list(
        rows("rational", "rational")
    )
    assert [k[j][1] for j in range(3, 8)] == [1, 130, 1666, 7862, 13362]
    euler = {x[:5]: x[5:] for x in rows("bracket", "excess-seven")}
    assert len(euler) == 15
    assert sum(f * max(-n, 0) for n, m, f in euler.values()) == 118
    assert sum(f * (m - max(n, 0)) for n, m, f in euler.values()) == 71
    assert k[7][1] - 71 == 13291
    h = sum(f * (m - n) for n, m, f in euler.values())
    assert h == 189
    # The marked coadjoint rows.
    bounds = {}
    count = Counter()
    dim = Counter()
    seen = set()
    for line in log("active").splitlines():
        if line.startswith("sum "):
            e, r, n = map(int, line.split()[1:])
            assert (count[e], dim[e]) == (r, n)
            bounds[e] = r
            continue
        e, *t = map(int, line.split())
        w = tuple(t[:5])
        assert sum(w) == e and w not in seen
        seen.add(w)
        f, a, b, c, i, j, d = t[5:]
        assert i + j + d == b and 0 <= i <= a and 0 <= j <= c and d >= 0
        count[e] += f * d
        dim[e] += f * b
    assert [bounds[e] for e in range(7, 15)] == [188, 3, 1, 0, 0, 0, 0, 0]
    assert [dim[e] for e in range(7, 15)] == [
        134281,
        143228,
        104635,
        52270,
        17378,
        3616,
        431,
        21,
    ]
    excess = Counter()
    widths = Counter()
    for s, *t in rows("secondary", "active"):
        e = sum(t[:5])
        f, a, b, r, d = t[5:]
        assert r + d == a and r <= b
        widths[s, e] += f * a
        excess[s, e] += f * d
    for s, e, n, r in rows("secondary", "sum"):
        assert (widths[s, e], excess[s, e]) == (n, r)
    assert [(k, v) for k, v in excess.items() if v] == [((6, 9), 1)]
    assert [widths[6, e] for e in range(8, 14)] == [270, 290, 124, 46, 6, 1]
    assert [widths[7, e] for e in range(9, 14)] == [9, 6, 0, 0, 0]
    assert (4, 2, 1, 1, 0, 142, 39, 3, 3) in rows("secondary", "cup")
    assert {(s, e): n for s, e, n in rows("tails")} == {
        (s, e): int(s == 7 and e == 8) * 3
        for s in (5, 6, 7)
        for e in range(8, 18)
        if e > 13 + (s == 5) or s == 7 and e == 8
    }
    sizes = [int(s.split()[-1]) for s in log("profiles").splitlines()]
    assert sizes == [79, 580, 483, 414, 1591] and sum(sizes[3:]) == 2005
    assert int(log("ninth")) == sum(sizes[:3]) - 235 == 907
    # Restrictions and the missing line.
    paired = restricted = 0
    for row in rows("cubic"):
        w = row[:5]
        _, c7, r, _, _, n, z = row[5:]
        v, m, f = euler[w]
        assert (m, n) == (c7 - r, m - v)
        assert n - z == int(w == (5, 1, 1, 1, -1))
        paired += f * n
        restricted += f * z
    assert paired == h and restricted == bounds[7]
    hidden = log("hidden").splitlines()
    assert hidden == [
        "source (451, 318) 248",
        "hidden 451",
        "target (4, 2, 1, 1, 0) (2450, 2356)",
        "pair rank 1584 True",
    ]
    assert 451 - 248 - 198 == 5 and 2356 - 862 + 92 - 3 + 1 == 1584
    totals = {j: (source, m, r) for j, source, m, r in rows("transported", "total")}
    assert totals == {77: (1, 47, 1), 78: (188, 5855, 187), 79: (3, 108, 3)}
    probes = Counter()
    for j, *t in rows("transported", "probe"):
        f, a, b, r, v, n = t[5:]
        assert f * v == n and r <= min(a, b)
        probes[j] += n
    assert all(probes[j] == n for j, (_, n, _) in totals.items())
    previous = 0
    for j, m, n, r in rows("rank"):
        assert (m, n) == (k[j - 1][1], k[j][1])
        assert m == r + previous
        previous = r
    assert previous == 6325
    for e, i, m, j in [
        (6, 1537, k[6][1], previous),
        (7, totals[77][-1], h, totals[78][-1] + 1),
        (8, 0, bounds[8], totals[79][-1]),
    ]:
        assert i + j == m
        print(f"excess {e}   {i} + {j} = {m}")
    print("excess 9 through 17   zero")


runpy = (
    "import sys,runpy;sys.path.insert(0,sys.argv[1]);"
    'sys.argv=sys.argv[2:];runpy.run_path(sys.argv[0],run_name="__main__")'
)


def wave_matrices(temp, action):
    for d, steps in ((temp / "upper", range(76, 80)), (temp, range(3, 8))):
        (d / "raw").mkdir()
        for n in steps:
            subprocess.run([action, str(n), "prepare"], cwd=d, check=True)
            if n != steps[0]:
                with (d / f"A{n}.log").open("w") as out:
                    subprocess.run([action, str(n)], cwd=d, stdout=out, check=True)


def rebuild(temp, odd):
    def py(name, *args):
        return subprocess.check_output(
            [sys.executable, "-IB", "-c", runpy, base, base / f"{name}.py", *args],
            cwd=temp,
            text=True,
        )

    def compare(name, value):
        if value != log(name):
            raise ValueError(f"Mismatch in {name}.log")
        (temp / f"{name}.log").write_text(value)
        print("Verified", name, flush=True)

    def compile_cpp(name):
        exe = temp / name
        subprocess.run(
            [
                os.environ.get("CXX", "c++"),
                "-std=c++20",
                "-O3",
                base / f"{name}.cpp",
                "-o",
                exe,
            ],
            check=True,
        )
        return exe

    actual = py("characters", odd)
    lead = (odd / "quartic.log").read_text()
    assert actual.startswith(lead)
    compare("profiles", actual[len(lead) :])
    compare("bracket", py("algebra"))
    compare("exterior", py("algebra", "--exterior"))
    compare("rational", py("algebra", "--rational"))
    for name in (
        "tails",
        "active",
        "secondary",
        "probes",
        "coproduct",
        "cubic",
        "hidden",
    ):
        compare(name, py(name))
    compare(
        "ninth", subprocess.check_output([compile_cpp("ninth")], cwd=temp, text=True)
    )
    action = compile_cpp("action")
    wave_matrices(temp, action)
    compare("transported", py("transported"))
    compare("rank", "".join(py("rank", str(n)) for n in range(4, 8)))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without -O for the verification.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Check transcript arithmetic only"
    )
    args = parser.parse_args()
    if not args.check:
        for key in (
            "OMP_NUM_THREADS",
            "OPENBLAS_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS",
        ):
            os.environ[key] = "1"
        with tempfile.TemporaryDirectory() as tmp:
            rebuild(Path(tmp), base.parent)
    arithmetic()
