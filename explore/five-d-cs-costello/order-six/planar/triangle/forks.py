"""Six-label trees with three leaves, packed at fixed pendant thresholds."""

import json
from functools import cache
from itertools import permutations, product
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from fractions import Fraction as Q
from paths import root, ceilfrac
from ternary import trees, can, code, pr, laws

from matching import assignments, forests, interiors
from tri import diags, orientation, sign, tri

HERE = Path(__file__).resolve().parent


def emit(out, leaves):
    # Centers 0--1--2 followed by leaves with the indicated parents.
    same = leaves[0] == leaves[1]
    layouts = [
        m for m in permutations(range(6)) if (m[3] < m[4] if same else m[0] < m[2])
    ]
    assert len(layouts) == 360
    print(*(i + 1 for m in layouts for i in m), file=out)
    pivots = [0, 1] if same else [0, 1, 2]
    edges = [(0, 1), (1, 2), *enumerate(leaves, 3)]
    targets = [[a + b - i for a, b in edges if i in (a, b)] for i in range(3)]
    count = 0
    for T in tri(6):
        graph = set(diags(T))
        adj = [{a + b - i for a, b in graph if i in (a, b)} for i in range(3, 9)]
        if sum(len(a) < 4 for a in adj) > 1:
            continue
        sigma = orientation(T)
        known = {tuple(sorted(t)): sign(t) for t in T}
        known[0, 1, 2] = 1
        for i in range(3, 9):
            known.update({(0, 1, i): 1, (0, 2, i): -1, (1, 2, i): 1})
        rows = list(assignments(T))
        blocks = list(interiors(T))

        @cache
        def signs(pivot, mate):
            tests = set()
            for x in sorted(adj[pivot]):
                choices = list(mate)
                choices[pivot] = x
                deck = set()
                for roots, s, v, _ in forests(T, choices, sigma, rows):
                    if roots != {pivot}:
                        continue
                    rem = []
                    for t in v:
                        if t in known:
                            s *= known[t]
                        else:
                            rem.append(t)
                    if rem:
                        deck.add((s, tuple(rem)))
                    elif s > 0:
                        break
                else:
                    if not deck:
                        return None
                    tests.add(tuple(sorted(deck)))
            return sorted(tests)

        records = []
        for m in layouts:
            if not all(m[j] + 3 in adj[m[i]] for i, j in edges):
                continue
            for p in pivots:
                pivot = m[p]
                if any(pivot not in V for V in blocks) or any(
                    len(adj[i]) < 4 for i in range(6) if i != pivot
                ):
                    continue
                choices = [r if i != p else (p,) for i, r in enumerate(targets)]
                for core in product(*choices):
                    mate = [None] * 6
                    for i, j in enumerate(core + leaves):
                        mate[m[i]] = m[j] + 3
                    checks = signs(pivot, tuple(mate))
                    if checks is not None:
                        records.append((m, p, checks))
                        if not checks:
                            break
        if records:
            print(len(records), *[j for t in T for j in t], file=out)
            count += len(records)
            for m, p, tests in records:
                print(*m, p, len(tests), file=out)
                for block in tests:
                    print(len(block), file=out)
                    for s, v in block:
                        print(s, len(v), *[i for t in v for i in t], file=out)
    print(0, file=out)
    return count


# Outward rounding of positive moments.
SCALE = 10**20
N = 48
M = 290


@cache
def moments(x, r):
    m = [Q(1)]
    for n in range(N):
        m.append(m[-1] * Q(x + n, x + r + n))
    total = Q((x + r - 1) * (x + r - 2), (r - 1) * (r - 2))
    tail = total - sum((i + 1) * u for i, u in enumerate(m[:-1]))
    assert tail > 0
    return [ceilfrac(x * SCALE) for x in m], ceilfrac(tail * SCALE)


def pair(x, r, y, s):
    a, t = moments(x, r)
    b, _ = moments(y, s)
    return Q(sum((i + 1) * a[i] * b[i] for i in range(N)) + t * b[N], SCALE**2)


def series(a, b, c):
    w = {1: Q(1, 3)}
    for d in range(1, 2 * M + 2, 2):
        w[d + 2] = w[d] * Q(d * d, (d + 3) * (d + 4))
    vals = []
    for k in range(3 - a, M + 1, 2):
        for l in range(2, M + 1, 2):
            mix = (
                k * pair(k, 3 + a, k + l, 3 + b) + l * pair(l, 3 + c, k + l, 3 + b)
            ) / (k + l)
            vals.append(root(w[k + a] * w[k + l + b] * w[l + c] * mix))
    assert M - 1 == 17**2
    tail = Q(2, 5 * 17**3)
    assert Q(2 * 9 * 3, 4 * 5 * 3) * (1 + Q(4, M)) / Q(12, 5) < Q(2, 5)
    return ceilfrac((sum(vals) + tail) * 10**10)


def data(out):
    costs = list(map(int, (HERE / "forks.txt").read_text().split()))
    shapes = trees(6)
    reps = sorted(set(can(t) for t in shapes))
    rank = costs[0]
    areas = costs[1:12]
    prices = dict(zip(reps, costs[12:], strict=True))
    area_avg = sum(x * y for x, y in zip(areas, laws(6), strict=True))
    tree_avg = 720 * sum(pr(t) * prices[can(t)] for t in shapes)
    print(*([rank] * 720), *areas, file=out)
    for t in shapes:
        print(code(t), prices[can(t)], file=out)
    return rank, area_avg, tree_avg


def run():
    with TemporaryDirectory() as temp:
        base = Path(temp)
        inp = base / "input"
        with inp.open("w") as out:
            prices = data(out)
            counts = [emit(out, r) for r in [(0, 0, 2), (0, 1, 2)]]
        assert counts == [60540, 91512]
        # Use the same list of oriented chambers, prices and four-mask
        # packing routine as the four-label paths. One mask is inactive.
        a = (HERE / "ternary.cpp").read_text().split("int main()")[0]
        (base / "ternary-checks.hpp").write_text(a)
        u, v = (HERE / "paths.cpp").read_text().split("int main()")
        start = u.split("long long test")[0] + "void init()" + v.split("  start();")[0]
        (base / "fork-checks.hpp").write_text(start + "  start();\n}\n")
        exe = base / "forks"
        subprocess.run(
            [
                "g++",
                "-I",
                temp,
                "-I",
                str(HERE),
                "-O3",
                "-std=c++17",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(HERE / "forks.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with inp.open() as stream:
            *vals, n, gap = map(
                int, subprocess.check_output([exe], stdin=stream, text=True).split()
            )
    assert vals == [2385356, 147559, 3564484, 115945] and n == 55239 and gap == 0
    mean = (sum(prices) + Q(gap, 6)) / 1000
    bounds = [series(*L) for L in [(2, 0, 1), (1, 1, 1)]]
    x, y = [Q(q, 10**10) for q in bounds]
    joint_squared = Q(360, 16) * mean * (x * x / 3 + y * y / 2)
    return dict(
        layouts=counts,
        assignments=vals[::2],
        maxima=vals[1::2],
        orbits=n,
        gap=gap,
        prices=list(map(str, prices)),
        weighted_mean_square_sum=str(mean),
        series_ceilings_1e10=bounds,
        upper_1e6=ceilfrac(root(joint_squared) * 10**6),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
