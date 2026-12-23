"""The two normal scalar degrees at order eight and the uniform upper range."""

import sys
from collections import Counter, defaultdict
from itertools import combinations, permutations
from math import comb
from pathlib import Path
from subprocess import check_output
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from doubles import nilpotent
from resonances import check, rank, split_table


def exps(w):
    for i in range(w + 1):
        for j in range(w + 1 - i):
            yield i, j, w - i - j


def dimensions():
    char = Counter()
    for j in range(2, 23):
        for v in exps(j):
            for k in range(3):
                w = list(v)
                w[k] -= 1
                char[tuple(w)] += 1
        char.subtract(exps(j - 1))
    assert min(char.values()) >= 0
    source = Counter({(0, 0, 0, 0): 1})
    for v, m in char.items():
        if not m:
            continue
        for _ in range(m):
            extra = Counter()
            for (length, x, y, z), q in source.items():
                a, b, c = x + v[0], y + v[1], z + v[2]
                if a + b + c > 21 or length >= 6 or max(a, b, c) > 14 - length:
                    continue
                extra[length + 1, a, b, c] += q
            source.update(extra)

    def sign(p):
        return (-1) ** sum(i > j for n, i in enumerate(p) for j in p[n + 1 :])

    def inv(h, j):
        r = 0
        for subset in combinations(range(3), j):
            for p in permutations(range(3)):
                v = tuple(6 + int(i in subset) + p[i] - i for i in range(3))
                r += sign(p) * source[h, *v]
        return r

    for h in range(7):
        v = [inv(h, j) for j in range(4)]
        total = v[3] - v[2] + v[1] - v[0]
        print("h", h, "translations", *v, "integrated", total)
        assert total == (0, 0, 0, 0, 1, 53, 1233)[h]
        if h < 3:
            assert not any(v)


def words(n, r, h):
    modes = [
        (i, d - i)
        for d in range(3, 2 * r + 3)
        for i in range(d + 1)
        if (2 * i - d) % n == 0
    ]
    weights = [i + j - 2 for i, j in modes]
    charges = [(i - j) // n for i, j in modes]
    data = defaultdict(list)

    def recurse(start, indices, occ, left, q):
        if not left:
            if len(indices) >= h and not q:
                data[sum(occ)].append((tuple(occ), tuple(indices)))
            return
        need = max(1, h - len(indices))
        for k in range(start, len(modes)):
            if sum(weights[k : k + need]) > left:
                break
            for cnt in range(1, left // weights[k] + 1):
                remain = left - cnt * weights[k]
                if remain < sum(weights[k + 1 : k + need]):
                    break
                charge = q + cnt * charges[k]
                if abs(charge) * (n - 2) > remain:
                    continue
                recurse(
                    k + 1,
                    indices + [k],
                    occ + [0] * (k - len(occ)) + [cnt],
                    remain,
                    charge,
                )

    recurse(0, [], [], 2 * r, 0)
    return modes, weights, data


def test(n, r, h):
    modes, weights, source = words(n, r, h)
    blocks = split_table(modes)
    need = 0
    for k in range(h, 2 * r + 1):
        dim = sum(
            comb(len(indices) - 1, k - 1)
            for cols in source.values()
            for _, indices in cols
        )
        if not dim:
            break
        print("degree", k, "dim", dim, flush=True)
        if k > h:
            need += dim * (-1) ** (k - h - 1)
    total = 0
    for length, cols in sorted(source.items()):
        if sum(comb(len(indices) - 1, h) for _, indices in source.get(length + 1, [])):
            rr = rank(cols, h, weights, blocks, 1009)
            total += rr
            print("length", length, "cols", len(cols), "rank", rr, flush=True)
    print("N", n, "R", r, "h", h, "expected", need, "rank", total, flush=True)
    assert total == need


def spectra():
    # At the lower indices the preceding planar degree is already known.
    # At weight zero allow degree seven with no degree-three frame factor.
    frames = {
        sum(u)
        for j in range(5)
        for u in combinations((3, 5, 7, 9), j)
        if not {5, 9} <= set(u)
    }
    assert max(frames) == 19
    no_three = {
        sum(u)
        for j in range(4)
        for u in combinations((5, 7, 9), j)
        if not {5, 9} <= set(u) and not {7, 9} <= set(u)
    }
    assert max(no_three) == 12
    print("frame upper list", sorted(frames))
    found = set()
    for n in range(2, 17):
        weights = [
            j - 2 for j in range(3, 31) for i in range(j + 1) if (2 * i - j) % n == 0
        ]
        for r, planar in ((2, [9]), (6, [9]), (13, [0, 3, 4, 7]), (14, [2, 5])):
            for h in range(1, 1 + 2 * r):
                if sum(weights[: h + 1]) > 2 * r:
                    break
                for j in planar:
                    a = 6 + 2 * r - h - j
                    if a in (no_three if j in (3, 5, 7) else frames):
                        found.add((r, j, h, a))
    print("T=13 possible (R,n,h,a)", sorted(found))
    assert found == {(2, 9, 1, 0), (6, 9, 1, 8), (6, 9, 2, 7), (6, 9, 4, 5)}
    for n in (3, 4):
        assert len(set(check(n, 2, 1))) == 1
    nilpotent(2, 1)
    for n in range(2, 9):
        assert len(set(check(n, 6, 4))) == 1
    # A charged pair at cost thirty requires N at most seventeen.
    for n in range(2, 18):
        costs = [
            j - 2 for j in range(3, 33) for i in range(j + 1) if (2 * i - j) % n == 0
        ]
        assert len(costs) >= 13
        assert sum(costs[:13]) > 34
        assert sum(costs[:12]) > 30
        assert sum(costs[:10]) >= 30
        if n >= 4:
            assert sum(costs[:9]) > 30
    for n in (2, 3):
        test(n, 15, 8)


def waves():
    with TemporaryDirectory() as folder:
        path = Path(folder) / "wavecheck"
        check_output(
            [
                "c++",
                "-std=c++20",
                "-O3",
                str(HERE / "scalar-eighteen.cpp"),
                "-o",
                str(path),
            ]
        )
        print(check_output([str(path)], text=True), end="")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions are required")
    dimensions()
    waves()
    spectra()
