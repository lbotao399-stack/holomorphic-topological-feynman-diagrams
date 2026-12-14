"""Joint bound on the planar sixth coefficient from matchings and stars."""

import json, subprocess
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
from matching import assignments, forests, interiors, pair_bound
from tri import diags, orientation, sign, tri
from ternary import trees, can, code, pr, laws

from star_bounds import second_moment

HERE = Path(__file__).resolve().parent


def conditions(T, edges, m, active, rows, sigma, known, r):
    center = m[0]
    choices = [3 + center] * 6
    for i in range(1 + r, 6):
        choices[m[i]] = 3 + m[i ^ 1]
    plans = set()
    for a, b in edges:
        if 3 + center not in (a, b):
            continue
        other = a + b - 3 - center
        if other >= 3 and other - 3 not in active:
            continue
        choices[center] = other
        tests = set()
        for roots, s, v, parents in forests(T, choices, sigma, rows):
            if roots & active != {center} or not all(
                parents[i] in active for i in active
            ):
                continue
            need = []
            for z in v:
                if z in known:
                    s *= known[z]
                else:
                    need.append(z)
            if not need and s > 0:
                break
            if need:
                tests.add((s, tuple(need)))
        else:
            if not tests:
                return None
            plans.add(tuple(sorted(tests)))
    return sorted(plans)


def layouts(r):
    if r == 1:
        for m in permutations(range(6)):
            if not (m[0] < m[1] and m[2] < m[3] and m[4] < m[5] and m[0] < m[2] < m[4]):
                continue
            for i in range(6):
                yield (m[i], m[i ^ 1]) + tuple(
                    m[j] for j in range(6) if i // 2 != j // 2
                )
    else:
        for m in permutations(range(6)):
            if tuple(sorted(m[1 : r + 1])) == m[1 : r + 1] and m[4] < m[5]:
                yield m


def emit(out, r):
    opts = list(layouts(r))
    assert len(opts) == {1: 90, 3: 60, 5: 6}[r]
    print(len(opts), *(i + 1 for m in opts for i in m), file=out)
    records = 0
    for ix, T in enumerate(tri(6)):
        edges = set(diags(T))
        possible = []
        for m in opts:
            links = [(m[0], m[i]) for i in range(1, r + 1)] + [
                (m[i], m[i + 1]) for i in range(1 + r, 6, 2)
            ]
            if all(tuple(sorted((3 + i, 3 + j))) in edges for i, j in links):
                possible.append((m, links))
        if not possible:
            continue
        rows = list(assignments(T))
        sigma = orientation(T)
        known = {tuple(sorted(t)): sign(t) for t in T}
        known[0, 1, 2] = 1
        for i in range(3, 9):
            known.update({(0, 1, i): 1, (0, 2, i): -1, (1, 2, i): 1})
        blocks = list(interiors(T))
        candidates = []
        for m, links in possible:
            outside = [a for a in blocks if m[0] not in a]
            active = set(range(6)).difference(*outside)
            if any((i in active) != (j in active) for i, j in links):
                continue
            checks = conditions(T, edges, m, active, rows, sigma, known, r)
            if checks is not None:
                candidates.append(
                    (
                        m,
                        checks,
                        sum(1 << k for k in active),
                        int(all(len(a) <= 2 for a in outside)),
                    )
                )
        if not candidates:
            continue
        print(len(candidates), *[j for t in T for j in t], file=out)
        records += len(candidates)
        for m, checks, mask, unique in candidates:
            print(*m, mask, unique, len(checks), file=out)
            for block in checks:
                print(len(block), file=out)
                for s, V in block:
                    print(s, len(V), *[a for t in V for a in t], file=out)
    print(0, file=out)
    return records


def run():
    costs = list(map(int, (HERE / "hulls.txt").read_text().split()))
    shapes = trees(6)
    reps = sorted(set(can(t) for t in shapes))
    rank = costs[0]
    areas = costs[1:12]
    prices = dict(zip(reps, costs[12:], strict=True))
    area_avg = sum(x * y for x, y in zip(areas, laws(6), strict=True))
    tree_avg = 720 * sum(pr(t) * prices[can(t)] for t in shapes)
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "hulls"
        inp = Path(temp) / "input"
        with inp.open("w") as out:
            print(*([rank] * 720), *areas, file=out)
            for t in shapes:
                print(code(t), prices[can(t)], file=out)
            counts = [emit(out, r) for r in (1, 3, 5)]
        # Share orientation, tree and leaf tests with the path calculation.
        for source, heading, marker in [
            ("ternary.cpp", "ternary-checks.hpp", "int main()"),
            ("paths.cpp", "hull-checks.hpp", "struct Cand"),
        ]:
            code_part, split, _ = (HERE / source).read_text().partition(marker)
            assert split
            (Path(temp) / heading).write_text(code_part)
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-I",
                temp,
                "-I",
                str(HERE),
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(HERE / "hulls.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with inp.open() as stream:
            *vals, N, gap = map(
                int, subprocess.check_output([exe], stdin=stream, text=True).split()
            )
    assert counts == [9576, 1905, 36]
    assert vals == [331502, 1001, 74649, 4667, 1702, 24]
    assert N == 55239 and gap == 0
    mean = (rank + area_avg + tree_avg + Q(gap, 6)) / 1000
    J = pair_bound()
    factor = (
        15 * J**3 / 120 + 60 * J * second_moment(3) / 26 + 6 * second_moment(5) / 29
    )
    upper = Q(34, 25)
    assert 0 < factor * mean < upper**2
    residual = Q(402623, 4725) - Q(130727, 16128) * Q(355, 113) ** 2 - upper - Q(5, 3)
    assert residual > Q(109, 50)
    return dict(
        layouts=counts,
        assignments=vals[::2],
        maxima=vals[1::2],
        orbits=N,
        gap=gap,
        prices=list(map(str, (rank, area_avg, tree_avg))),
        weighted_mean_square_sum=str(mean),
        joint_signed_upper=str(upper),
        remaining_threshold=str(residual),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
