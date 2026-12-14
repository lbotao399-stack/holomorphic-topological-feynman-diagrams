"""All powers on five-leaf stars and on three-leaf stars with one pair."""

import json, subprocess
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
from matching import assignments, forests, interiors, pair_bound
from tri import diags, orientation, sign, tri
from ternary import trees, can, code, pr, laws

HERE = Path(__file__).resolve().parent


def conditions(T, edges, m, active, rows, sigma, known, r):
    # Every incident active edge gives the same determinant sign test at the center.
    center = m[0]
    choices = [3 + center] * 6
    if r == 3:
        choices[m[4]] = 3 + m[5]
        choices[m[5]] = 3 + m[4]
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
            if roots & active != {center} or not all(parents[i] in active for i in active):
                continue
            need = []
            for triple in v:
                if triple in known:
                    s *= known[triple]
                else:
                    need.append(triple)
            if not need and s > 0:
                break
            if need:
                tests.add((s, tuple(need)))
        else:
            if not tests:
                return None
            plans.add(tuple(sorted(tests)))
    return sorted(plans)


def emit(out, r):
    layouts = [
        p
        for p in permutations(range(6))
        if tuple(sorted(p[1 : r + 1])) == p[1 : r + 1] and p[4] < p[5]
    ]
    assert len(layouts) == (60 if r == 3 else 6)
    print(*(i + 1 for p in layouts for i in p), file=out)
    n = 0
    for T in tri(6):
        graph = set(diags(T))
        options = []
        for m in layouts:
            links = [(3 + m[0], 3 + i) for i in m[1 : r + 1]]
            if r == 3:
                links.append((3 + m[4], 3 + m[5]))
            if all(tuple(sorted(e)) in graph for e in links):
                options.append(m)
        if not options:
            continue
        rows = list(assignments(T))
        sigma = orientation(T)
        known = {tuple(sorted(t)): sign(t) for t in T}
        known[0, 1, 2] = 1
        for i in range(3, 9):
            known.update({(0, 1, i): 1, (0, 2, i): -1, (1, 2, i): 1})
        blocks = list(interiors(T))
        records = []
        for m in options:
            possibilities = [set(range(6))]
            if r == 3 and set(m[4:]) in blocks:
                possibilities.append(set(m[:4]))
            for active in possibilities:
                if any(active & b and m[0] not in b for b in blocks):
                    continue
                checks = conditions(T, graph, m, active, rows, sigma, known, r)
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


def second_moment(r):
    # Truncate the integral of (1-x^2)^(1/r) with all omitted terms negative.
    term = z = Q(1)
    for n in range(1, 513):
        term *= Q(r * (n - 1) - 1, r * n)
        z += term / (2 * n + 1)
    a = Q(2 * r * r, (r + 1) * (2 * r + 1)) ** r
    e = Q(r, r + 1) ** r
    mixed = e * z**r / 4
    angular = 1 - Q(6 * r, r + 1) * a + Q(3 * r, r + 2) * (mixed - e / 2 + 2 * e * e)
    pi_upper = Q(355, 113)
    assert (
        16 * sum(Q((-1) ** i, (2 * i + 1) * 5 ** (2 * i + 1)) for i in range(7))
        - 4 * (Q(1, 239) - Q(1, 3 * 239**3))
        < pi_upper
    )
    return angular * Q(1 if r == 3 else 9, r**r) * pi_upper ** (r - 1) / 2 ** (3 * r - 1)


def run():
    shapes = trees(6)
    reps = sorted(set(can(t) for t in shapes))
    costs = list(map(int, (HERE / "star_bounds.txt").read_text().split()))
    rank, areas, prices = costs[:720], costs[720:731], dict(zip(reps, costs[731:], strict=True))
    rank_avg = Q(sum(rank), 720)
    area_avg = sum(x * y for x, y in zip(areas, laws(6), strict=True))
    tree_avg = 720 * sum(pr(t) * prices[can(t)] for t in shapes)
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "star_bounds"
        inp = Path(temp) / "input"
        with inp.open("w") as out:
            print(*rank, *areas, file=out)
            for t in shapes:
                print(code(t), prices[can(t)], file=out)
            counts = [emit(out, r) for r in (3, 5)]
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
                str(HERE / "star_bounds.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with inp.open() as stream:
            n3, n5, orbits, largest, large5, gap = map(
                int, subprocess.check_output([exe], stdin=stream, text=True).split()
            )
    assert orbits == 55239 and large5 == 75
    mean = (rank_avg + area_avg + tree_avg + Q(gap, 6)) * Q(3, 100)
    J3, J5 = map(second_moment, (3, 5))
    assert 0 < 60 * mean * J3 * pair_bound() < Q(3, 2) ** 2
    assert 0 < 6 * large5 * J5 < Q(1, 30) ** 2
    return dict(
        layouts=counts,
        assignments=[n3, n5],
        orbits=orbits,
        maxima=[largest, large5],
        gap=gap,
        prices=list(map(str, (rank_avg, area_avg, tree_avg))),
        three_leaf_mean_square_sum=str(mean),
        angular_moment_ceilings_1e12=[-((-J * 10**12) // 1) for J in (J3, J5)],
        signed_upper=["3/2", "1/30"],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
