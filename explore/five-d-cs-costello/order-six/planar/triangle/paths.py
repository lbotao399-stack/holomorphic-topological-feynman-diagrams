"""Signed bound on all path-plus-pair supports in the planar sixth coefficient."""

import json
import subprocess
from math import isqrt, comb
from bisect import bisect_right
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
from matching import assignments, forests, interiors, pair_bound
from tri import diags, orientation, sign, tri
from ternary import trees, can, code, pr, laws

HERE = Path(__file__).resolve().parent



def plans(T, m, graph, active, rows, known, sigma, target):
    center = m[1]
    choices = [None] * 6
    for i, j in enumerate([1, 0, target, 2, 5, 4]):
        choices[m[i]] = 3 + m[j]
    tests = []
    for a, b in graph:
        if 3 + center not in (a, b):
            continue
        other = a + b - 3 - center
        if other >= 3 and other - 3 not in active:
            continue
        choices[center] = other
        deck = set()
        for roots, s, v, parents in forests(T, choices, sigma, rows):
            if roots & active != {center} or not all(
                parents[i] in active for i in active
            ):
                continue
            need = []
            for tri in v:
                if tri in known:
                    s *= known[tri]
                else:
                    need.append(tri)
            if not need and s > 0:
                break
            if need:
                deck.add((s, tuple(need)))
        else:
            if not deck:
                return None
            tests.append(tuple(sorted(deck)))
    return sorted(set(tests))


def emit(out):
    layouts = [p for p in permutations(range(6)) if p[0] < p[3] and p[4] < p[5]]
    layouts += [p[3::-1] + p[4:] for p in layouts]
    assert len(layouts) == 360
    print(*(i + 1 for p in layouts for i in p), file=out)
    n = 0
    for T in tri(6):
        graph = set(diags(T))
        rows = list(assignments(T))
        known = {tuple(sorted(t)): sign(t) for t in T}
        known[0, 1, 2] = 1
        for i in range(3, 9):
            known.update({(0, 1, i): 1, (0, 2, i): -1, (1, 2, i): 1})
        sigma = orientation(T)
        blocks = list(interiors(T))
        records = []
        for m in layouts:
            if not all(
                tuple(sorted([m[i] + 3, m[j] + 3])) in graph
                for i, j in [(0, 1), (1, 2), (2, 3), (4, 5)]
            ):
                continue
            poss = [set(range(6))]
            if set(m[4:]) in blocks:
                poss.append(set(m[:4]))
            for active in poss:
                if any(active & b and m[1] not in b for b in blocks):
                    continue
                for target in (1, 3):
                    checks = plans(T, m, graph, active, rows, known, sigma, target)
                    if checks is not None:
                        records.append((m, checks))
        if records:
            print(len(records), *[j for a in T for j in a], file=out)
            n += len(records)
            for m, checks in records:
                print(*m, len(checks), file=out)
                for block in checks:
                    print(len(block), file=out)
                    for s, V in block:
                        print(s, len(V), *[a for t in V for a in t], file=out)

    print(0, file=out)
    return n


SCALE = 10**20


def ceilfrac(x):
    return -((-x.numerator) // x.denominator)


def root(x):
    return Q(1 + isqrt(SCALE**2 * x.numerator // x.denominator), SCALE)


def marginals(i, n):
    if i == 0:
        return 0, 0
    x = Q(i, n)
    # Choose y in [1/2,1] and compute -log x = -log y + k log 2.
    k = 0
    y = x
    while y < Q(1, 2):
        y *= 2
        k += 1

    def lg(z):
        t = (1 - z) / (1 + z)
        return 2 * sum(t ** (2 * j + 1) / (2 * j + 1) for j in range(32))

    l = lg(y) + k * lg(Q(1, 2))
    error = (k + 1) * Q(3, 3**65)
    a = x * x * (28 * x + (12 * x + 18) * (l + error) - 27)
    b = x * x * (-6 * x * l - 8 * x + 9)
    return ceilfrac(a * SCALE), ceilfrac(b * SCALE)


def moments(n):
    # Strict additional safety in each bin for both endpoint logarithm enclosures.
    c = [marginals(i, n) for i in range(n + 1)]
    a, b = zip(*[(x - X + 2, y - Y + 2) for (X, Y), (x, y) in zip(c, c[1:])])
    assert min(a + b) > 0
    # Floor every lower endpoint ratio to a grid.
    g = 4096
    levels = {}
    for i, e in enumerate(a):
        for j, f in enumerate(b):
            k = j * g // (i + 1)
            levels[k] = levels.get(k, 0) + e * f
    idx = sorted(levels)
    prefix = [(0, 0, 0)]
    for k in idx:
        v = levels[k]
        x, y, z = prefix[-1]
        prefix.append((x + v, y + k * v, z + k * k * v))

    def R(L, P):
        if P == 0:
            return L * L * SCALE * SCALE
        a, b, c = prefix[bisect_right(idx, (L * g) // P)]
        return -((-((L * g) ** 2) * a + 2 * L * g * P * b - P * P * c) // (g * g))

    return R


def square(j, N, R):
    n = 2 * j
    M = N * N

    def prim(b):
        return b**n * (
            1 - Q(3 * n, n + 1) * b + Q(3 * n, n + 2) * b * b - Q(n, n + 3) * b**3
        )

    ends = [M - i * i for i in range(N + 1)]
    P = [prim(Q(i, M)) for i in ends]
    W = [ceilfrac((a - b) * SCALE) for a, b in zip(P, P[1:])]
    num = 0
    for i in range(N):
        b, B = ends[i + 1], ends[i]
        for k in range(i, N):
            d, D = ends[k + 1], ends[k]
            L = SCALE - SCALE * b * d // (n * (M * M - b * d))
            if L <= 0:
                continue
            h = M * M - B * D
            assert h > 0
            u = SCALE * b * (M - D) * M // (n * (M - b) * (M * M - b * D))
            v = SCALE * d * (M - B) * M // (n * (M - d) * (M * M - d * B))
            bound = max(0, L - isqrt(u * v)) ** 2 * SCALE**2 + 2 * (
                1 + isqrt(R(L, u) * R(L, v))
            )
            num += -((-(1 if i == k else 2) * W[i] * W[k] * bound) // (h * h))
    return Q(num * M**4, 27 * SCALE**6)


def coarse(j):
    n = 2 * j
    K = 1024
    s = 0
    for k in range(K):
        m = n + k
        d = (m * (m + 1) * (m + 2) * (m + 3)) ** 2
        s += -((-4 * n * n * (k + 1) * SCALE * SCALE) // d)
    return Q(s, SCALE * SCALE) + Q(4 * n * n, 6 * (n + K - 1) ** 6)


def total(N=384, M=256, Z=16):
    R = moments(M)
    s = Q(0)
    ceilings = []
    for j in range(1, 257):
        a = square(j, N, R) if j <= Z else coarse(j)
        if j <= Z:
            ceilings.append(ceilfrac(a * 10**14))
        s += Q(comb(2 * j, j), 4**j) * root(a)
    # coarse tail for j>256
    tail = Q(1, 10 * 16**3)
    return s + tail, ceilings


def run():
    shapes = trees(6)
    reps = sorted(set(can(t) for t in shapes))
    costs = list(map(int, (HERE / "paths.txt").read_text().split()))
    rank, areas, prices = (
        costs[:720],
        costs[720:731],
        dict(zip(reps, costs[731:], strict=True)),
    )
    rank_avg = Q(sum(rank), 720)
    area_avg = sum(x * y for x, y in zip(areas, laws(6), strict=True))
    tree_avg = 720 * sum(pr(t) * prices[can(t)] for t in shapes)
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "paths"
        inp = Path(temp) / "input"
        with inp.open("w") as out:
            print(*rank, *areas, file=out)
            for t in shapes:
                print(code(t), prices[can(t)], file=out)
            counts = emit(out)
        # Use the shared chamber checks without either of their command-line entry points.
        preamble, driver, _ = (HERE / "ternary.cpp").read_text().partition("int main()")
        assert driver
        (Path(temp) / "ternary-checks.hpp").write_text(preamble)
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-I",
                temp,
                "-I",
                str(HERE),
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(HERE / "paths.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with inp.open() as stream:
            n3, orbits, largest, gap = map(
                int, subprocess.check_output([exe], stdin=stream, text=True).split()
            )
    assert (counts, n3, orbits, largest, gap) == (29370, 1095276, 55239, 117796, 0)
    mean = (rank_avg + area_avg + tree_avg + Q(gap, 6)) / 1000
    assert 0 < mean < 10979
    bound, ceilings = total()
    upper = ceilfrac(bound * 10**9)
    assert 180 * mean * pair_bound() * Q(upper, 10**9) ** 2 / 16 < Q(5, 3) ** 2
    residual = Q(20064067111691, 9653364000000) - Q(5, 3)
    assert residual > Q(2, 5)
    return dict(
        layouts=counts,
        assignments=n3,
        orbits=orbits,
        maximum=largest,
        gap=gap,
        prices=list(map(str, (rank_avg, area_avg, tree_avg))),
        mean_square_sum=str(mean),
        moment_ceilings_1e14=ceilings,
        series_ceiling_1e9=upper,
        signed_upper="5/3",
        remaining_threshold=str(residual),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
