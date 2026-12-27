"""Four strict fields, two ordered adjoints, two frozen fields."""

from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess, sys
from flint import nmod_mat

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent))
from frame9 import multiplicity

assert __debug__


def rows(file, n):
    for line in file.read_text().splitlines():
        items = list(map(int, line.split()))
        assert len(items) % 2 == 0
        row = dict(zip(items[::2], items[1::2], strict=True))
        assert 2 * len(row) == len(items) and min(row) >= 0 and max(row) < n
        yield row


def run(folder, prime, start, stop, first, cuts):
    path = folder / f"from{start}"
    cmd = [folder / "transfer", str(start), str(stop), str(first), path]
    transcript = subprocess.check_output(cmd, text=True).splitlines()
    d = cuts[-1]
    free = Counter()
    by = Counter()
    fresh = 0
    for line in transcript:
        z = line.split()
        if z[0] == "block":
            i, j, k, B, Y, lo, hi, left, _ = map(int, z[1:])
            assert B == lo + hi + left
            continue
        assert z[0] == "sector"
        s, q, u, v, extra, rank, H, used, N = map(int, z[1:])
        w = 9 + (u == 0) + (v == 0), 10 - (31 - s - q) + (v == 1), 10 - q + (u == 2)
        assert w == (i, j, k) and N == B and H == left
        free[s] += H
        if s == 7:
            assert H == 2 * multiplicity((13, -3, -3), w) + multiplicity(
                (12, -2, -3), w
            )
        if s == 8:
            assert H == 0
        if s < stop:
            fresh += H
        assert used == fresh
        tag = path / f"test.{s}.{q}.{u}.{v}"
        assert len(list(rows(tag, d))) == rank
        by[s, w[0]] += rank
    assert fresh == d
    assert cuts[:-1] == [
        sum(n for k, n in free.items() if k < j) for j in range(start, stop)
    ]
    M = []
    for s, i in sorted(by, key=lambda x: (x[0], -x[1])):
        if by[s, i] == 0:
            continue
        for file in sorted(path.glob(f"test.{s}.*")):
            if 9 + sum(z == "0" for z in file.name.split(".")[-2:]) == i:
                M.extend(rows(file, d))
        result = []
        for cut in cuts[:-1]:
            C = nmod_mat(len(M), d - cut, prime)
            for j, row in enumerate(M):
                for col, val in row.items():
                    if col >= cut:
                        C[j, col - cut] = val
            result.append(d - cut - C.rank())
        print("test", s, i, "rows", len(M), "nullities", *result, flush=True)
    assert result == ([4, 4, 0] if start == 4 else [0])
    print("free", sorted(free.items()), flush=True)


if __name__ == "__main__":
    sys.stdout.flush()
    subprocess.run([sys.executable, "-IBu", str(here / "rational.py")], check=True)
    for prime in (1009, 1013):
        print("prime", prime, flush=True)
        with TemporaryDirectory() as tmp:
            folder = Path(tmp)
            subprocess.run(
                [
                    "c++",
                    "-O3",
                    "-std=c++20",
                    f"-DPRIME={prime}",
                    str(here / "frame.cpp"),
                    "-o",
                    str(folder / "transfer"),
                ],
                check=True,
            )
            run(folder, prime, 4, 7, 10, [0, 32, 214, 416])
            run(folder, prime, 7, 8, 11, [0, 56])
