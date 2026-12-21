"""Adjacent degrees at h=0 on the mixed orbit and its open complement."""

import os
import sys
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import comb, factorial
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parent))
from mixed import coeff, dims, tab, write
from nonlinear import operations
from rank3 import C, L, P, differential, echelon, ratio, reorder, rows
from transport import evaluate

BASE = Path(__file__).resolve().parent
D = dims()


def compile_worker(folder, name, source):
    run(
        [
            os.getenv("CXX", "c++"),
            "-O3",
            "-std=c++20",
            str(BASE / source),
            "-o",
            str(folder / name),
        ],
        check=True,
    )


def positive_targets(folder):
    # d=18. Count the fixed-pole coefficient strings, discarding only
    # the top scalar at M=11, for which all poles will be used together.
    possible = defaultdict(list)
    for e, items in enumerate(D):
        for (k, m, x, z), dim in items.items():
            for s, b in product(range(2), repeat=2):
                K = k + s + b
                g = e - 15 - s - b
                M = (e + k) // 2
                if g not in (0, 2, 3, 5) or M < 11 or (g, M) == (5, 11):
                    continue
                t = 5 - x // 2 - s + b
                v = 5 + 3 * t + 3 * s - 2 * b - z
                sg = (-1) ** ((15 - v - M) % 2)
                possible[g, v, sg].append((t, K, m, (e, k, m, x, z), dim))
    Vmin = min(v for g, v, sg in possible)
    groups = defaultdict(Counter)
    for h, g, v, sg, lo, hi, mult in coeff(0):
        for r in range(3, v - Vmin + 1):
            if (g, v - r, sg * (-1) ** r) not in possible:
                continue
            for d in range(r - 3, -1, -2):
                for k in range(min(2 * d, hi - lo) + 1):
                    groups[g, v - r, sg * (-1) ** r, lo - d + k, hi + d - k][h] += mult
    pieces = defaultdict(list)
    weights = {}
    targets = {}
    for (g, v, sg, lo, hi), count in groups.items():
        for t, K, m, key, dim in possible[g, v, sg]:
            if not lo <= t <= hi:
                continue
            e, k, _, x, z = key
            assert e + k <= 30 and k + m <= 14 and e <= 23 and e >= 1
            targets[key] = dim
            block = g - 1, v, lo, hi, K, m
            pieces[block].append(key)
            weights[block] = count[0]
    total = Counter()
    for key, entries in pieces.items():
        g = key[0] + 1
        M = (15 + g + key[4]) // 2
        total[g, M] += sum(targets[u] for u in entries) * weights[key]
    print("other degree 18", sorted(total.items()))

    def work(name, entries):
        (folder / "blocks").write_text(
            "".join(" ".join(map(str, row)) + "\n" for row in entries)
        )
        result = run(
            [str(folder / "worker"), name],
            cwd=folder,
            text=True,
            capture_output=True,
            check=False,
        )
        if result.returncode:
            raise RuntimeError(result.stderr)
        for line in result.stdout.splitlines():
            yield tuple(map(int, line.split()))

    pos = {}
    for e, k, m, x, z, r, n, a, b in work("positive", sorted(targets)):
        key = e, k, m, x, z
        assert r == x + z - (e + k) // 2 and targets[key] == n and a + b <= n
        pos[key] = n - a - b
    assert targets.keys() == pos.keys()
    tests = {}
    for key, entries in pieces.items():
        n = sum(targets[t] for t in entries)
        s = sum(pos[t] for t in entries)
        if s:
            tests[key] = n, s
    checked = set()
    for row in work("joint", [(*key, *v) for key, v in sorted(tests.items())]):
        key = row[:6]
        n, s, u, v, r = row[6:]
        assert (n, s) == tests[key] and n - u - v == r == 0
        checked.add(key)
    assert checked == tests.keys()
    print("positive blocks", len(pos), "joint blocks", len(checked), "remaining", 0)


def normal_counts(g0, M, d):
    # Sum the entire character, including all three normal indices.
    lengths = Counter()
    for g in (2, 3) if g0 == 2 else (g0,):
        root = {0: -3, 2: -4, 3: -5, 5: -6}[g]
        assert M % 2 == int(g in (0, 5))
        radius = int(g in (2, 3))
        for t, s, b in product(range(-radius, radius + 1), range(2), range(2)):
            e = 33 - d + g + s + b
            k = 2 * M - e
            if k < 0:
                continue
            for (i, m, x, z), dim in D[e].items():
                if i != k:
                    continue
                j = 5 - x // 2 - s + b - t
                r = root - 5 + z - 3 * (t + j) - 3 * s + 2 * b
                n = max(0, 1 + (r - abs(j)) // 2)
                if n:
                    assert m + k + s + b <= 15 and e + k <= 30
                    lengths[m - r] += dim * n
    return lengths


def neighbors(folder):
    tests = []
    expected = []
    for d, g, M, r0, r1 in [
        (16, 0, 9, 8, 64),
        (16, 2, 10, 32, 8),
        (18, 2, 10, 8, 64),
        (18, 5, 11, 8, 160),
    ]:
        dims = [normal_counts(g, M, i) for i in (d - 1, d, d + 1)]
        lo = min(min(a) for a in dims)
        hi = max(max(a) for a in dims)
        assert hi - lo <= 4 and M - lo + 1 <= 8
        expected.append(tuple(sum(a.values()) for a in dims))
        tests.append(
            (d, g, 0, 0, 0, 2 * M - (33 - d) - g, lo, hi, expected[-1][1], r0, r1)
        )
    inputs = []
    for i, line in enumerate(evaluate(folder, tests)):
        assert line[:3] == expected[i]
        side = line[3 + int(i >= 2)]
        print(
            "ordinary degree",
            tests[i][0],
            "ideal",
            tests[i][1],
            "sizes",
            *line[:3],
            "outer rank bound",
            side,
        )
        inputs.append(side)
    assert inputs == [2340, 34988, 28576, 52872]


T = ("Y", 0, 2)


@lru_cache(None)
def lists_all(length, amax, bsum):
    if length == 0:
        return [((), 0)] if bsum == 0 else []
    if length > bsum or amax < 0:
        return []
    out = []
    for s in range(1, bsum - length + 2):
        for a in range(max(2 - s, 0), amax + 1):
            for tail, u in lists_all(length - 1, amax - a, bsum - s):
                out.append(((("Y", a, s),) + tail, a + u))
    return out


@lru_cache(None)
def corrections(letter):
    X, p, s = letter
    answer = defaultdict(int)
    if X != "Y":
        for v in range(1, p):
            for h in range(1, p - v + 1):
                value = s + 1 if X == "A" else ratio(2 * s + 3, 2)
                answer[(("D", v, 0), (X, p - v - h, s + 1), ("Y", h, 1))] -= value
    else:
        for w in range(1, s + 1):
            f = ratio(factorial(2 * w + 1), 4**w * factorial(w) ** 2)
            for seq, a in lists_all(w + 1, p, s + 1):
                coeff = f * seq[-1][2] * ratio(1, 2 ** seq.count(T))
                answer[(("D", p - a, w),) + tuple(sorted(seq))] -= coeff
            for seq, a in lists_all(w + 1, p + 1, s):
                v = p + 1 - a
                z = v
                y = 0
                B = 0
                for length in range(w + 1):
                    i = w - length
                    if length:
                        z += seq[length - 1][1]
                        y += seq[length - 1][2]
                        B = B * ratio((2 * i + 3) * seq[length - 1][2], 2 * (1 + y))
                    B = (B + ratio(comb(w, i) * z, 2 * (i + 1) * (1 + y))) % P
                coeff = (seq[-1][1] + ratio(v, w + 1) + B * seq[-1][2]) * ratio(
                    1, 2 ** seq.count(T)
                )
                answer[(("A", v, w),) + tuple(sorted(seq))] -= coeff
    return {k: v % P for k, v in answer.items() if v % P}


def full_rank3(row):
    # Add the normal terms to the fixed-pole leading action.
    b, j, u, c, k, bx, bz, jz, r, word = row
    assert not b + j
    full = tuple(sorted(word + (C,) * c))
    out = defaultdict(int, differential(row, leading=True))

    def emit(v, others, nk, nr):
        if nk <= 0:
            return
        sign, key = reorder(others)
        if not sign:
            return
        plain = tuple(x for x in key if x != C)
        out[b, j, u, int(C in key), nk, bx, bz, jz, nr, plain] += v * sign

    if r:
        emit(-r, (C,) + full, k - 1, r - 1)
    exterior = 0
    for i, (kind, v, w) in enumerate(full):
        if kind == "Y" and w in (1, 2):
            letter = ("D", v, 0) if w == 1 else ("A", v + 1, 0)
            value = -1 if w == 1 else -v - 1
            emit(value, (letter,) + full[:i] + full[i + 1 :], k - 1, r)
        for repl, value in corrections((kind, v, w)).items():
            others = (
                full[:i] + tuple(x for x in repl if x not in (L, T)) + full[i + 1 :]
            )
            emit((-1) ** exterior * value, others, k - repl.count(T), r + repl.count(L))
        exterior += kind != "Y"
    return {key: v % P for key, v in out.items() if v % P}


def complement():
    for u in (0, 3):
        levels = [
            [x for x in rows(d) if x[0] + x[1] == 0 and x[2] == u] for d in (15, 16, 17)
        ]
        A, B = [{a: full_rank3(a) for a in level} for level in levels[:2]]
        for matrix, L0 in zip((A, B), levels[1:]):
            targets = set(L0)
            assert all(x.keys() <= targets for x in matrix.values())
        for x in A.values():
            z = Counter()
            for t, k in x.items():
                for w, y in B[t].items():
                    z[w] += k * y
            assert all(v % P == 0 for v in z.values())
        s = len(echelon(A.values()))
        t = len(echelon(B.values()))
        print("rank-three restriction", u, *map(len, levels), s, t, len(B) - s - t)
        assert len(B) - s - t == (15 if u else 0)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    with TemporaryDirectory() as directory:
        folder = Path(directory)
        write(tab(), folder)
        compile_worker(folder, "worker", "mixed.cpp")
        positive_targets(folder)
        operations(folder)
        compile_worker(folder, "slice", "nonlinear.cpp")
        neighbors(folder)
        complement()
