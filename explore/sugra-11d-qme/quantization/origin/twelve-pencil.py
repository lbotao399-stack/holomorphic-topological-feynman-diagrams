"""Graded normal minors at order twelve."""

import sys
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory, TemporaryFile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from doubles import linear, words
from resonances import dimensions, split_table, support, terms

HERE = Path(__file__).resolve().parent
p = 251


def cases():
    frames = {sum(c) for j in range(5) for c in combinations((3, 5, 7, 9), j)}
    for n in range(2, 7):
        start = 2 * n - 2 if n >= 3 else 1
        for r in range(start, 11):
            dims, _, b = dimensions(n, r, 2 * r)
            w = 2 * (21 - r)
            if w >= 32:
                degrees = range(0 if w == 38 else 9, 7 + 2 * r)
            else:
                degrees = {30: (12,), 28: (11,), 26: (), 24: (), 22: (9,)}[w]
            for h in range(2, 2 * r):
                if not b[h] or not sum(dims[h + 1].values()):
                    continue
                if r == 10 and h == 2:
                    continue
                rows = [
                    (a, 6 + 2 * r - h - a)
                    for a in sorted(frames)
                    if 6 + 2 * r - h - a in degrees
                ]
                if rows:
                    yield n, r, h, rows


def data(n, r, h, path):
    modes, weights, _, balanced = support(n, r)
    blocks = split_table(modes)
    dims, _toric, ranks = dimensions(n, r, h + 1)

    def group(j):
        groups = defaultdict(list)
        if n == 2:
            w = words(modes, weights, r, j, nonnegative=j == h + 1)
        else:
            w = (
                (sum(occ), occ, [i for i, c in enumerate(occ) if c]) for occ in balanced
            )
        for g, occ, idx in w:
            q = g - sum(occ)
            if q < -1 or len(idx) < j:
                continue
            profile = (
                tuple(weights[i] for i in idx for _ in range(occ[i]))
                if n == 2
                else (len(occ),)
            )
            groups[sum(occ), profile, q].append((occ, idx))
        ids = {}
        sizes = {}
        for key, values in sorted(groups.items()):
            offset = len(ids)
            for occ, idx in values:
                for subset in combinations(idx[1:], j - 1):
                    mask = (1 << idx[0]) + sum(1 << u for u in subset)
                    ids[occ, mask] = len(ids)
            sizes[key] = len(ids) - offset
        return groups, ids, sizes

    targets, tid, tsizes = group(h + 1)
    sources, sid, ssizes = group(h)

    def emit(mat, ids, norm):
        vals = [(ids[k], c * norm % p) for k, c in mat.items() if c % p]
        print(len(vals), *(a for t in vals for a in t), file=path)

    print(n, r, h, ranks[h], file=path)
    for j, groups, ids, sizes in (
        (h + 1, targets, tid, tsizes),
        (h, sources, sid, ssizes),
    ):
        count = 0
        print(len(groups), len(ids), sum(dims[j].values()), file=path)
        for key, values in sorted(groups.items()):
            m, profile, q = key
            print(m, q, sizes[key], sizes.get((m, profile, q + 1), 0), file=path)
            for occ, idx in values:
                norm = pow(weights[idx[0]] * occ[idx[0]], -1, p)
                if n == 2:
                    up = linear(occ, idx, j, weights, modes, -1)
                    down = linear(occ, idx, j, weights, modes, 1)
                if j == h:
                    bracket = terms(occ, idx, h, weights, blocks)
                    diag = linear(occ, idx, j, weights, modes, 0)
                for subset in combinations(idx[1:], j - 1):
                    mask = (1 << idx[0]) + sum(1 << u for u in subset)
                    assert ids[occ, mask] == count
                    count += 1
                    if n == 2:
                        e, b = next(up)
                        if q >= 0:
                            emit(e, ids, norm)
                    if j > h:
                        continue
                    if n == 2:
                        emit(b, tid, norm)
                        if q < 0:
                            continue
                        f, c = next(down)
                        emit(f, ids, norm)
                        if q > 0:
                            emit(c, tid, norm)
                    emit(next(diag)[1], tid, norm)
                    emit(next(bracket), tid, norm)
        assert count == len(ids)


def main():
    losses = {
        (2, 4, 2): 1,
        (3, 4, 2): 1,
        (2, 5, 2): 1,
        (2, 7, 2): 4,
        (3, 7, 2): 4,
        (4, 7, 2): 1,
        (2, 10, 3): 6,
        (3, 10, 3): 6,
        (4, 10, 3): 1,
    }
    with TemporaryDirectory() as d:
        binary = Path(d) / "check"
        check_output(
            [
                "c++",
                "-std=c++20",
                "-O3",
                str(HERE / "twelve-pencil.cpp"),
                "-o",
                str(binary),
            ]
        )
        for n, r, h, rows in cases():
            with TemporaryFile(mode="w+") as f:
                data(n, r, h, f)
                f.seek(0)
                text = check_output([str(binary)], stdin=f, text=True).strip()
                print(text, "frame and plane", rows, flush=True)
                assert int(text.split()[-1]) == losses.pop((n, r, h), 0)
                if r == 7 and h == 2:
                    grades = list(
                        map(int, text.split("grades")[1].split("valuation")[0].split())
                    )
                    assert grades == {2: [1, 3, 3, 3], 3: [0, 1, 1, 2], 4: [0]}[n]
    assert not losses


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    main()
