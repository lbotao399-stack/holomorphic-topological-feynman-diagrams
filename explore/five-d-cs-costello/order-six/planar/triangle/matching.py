"""Perfect matching contributions to the static six-label Hermite expansion."""

import json
import subprocess
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb
from pathlib import Path
from tempfile import TemporaryDirectory

from support import separators
from ternary import can, code, laws, pr, trees
from tri import chord, diags, orientation, sign, tri

HERE = Path(__file__).resolve().parent


def assignments(T):
    """Assign every edge to an interior endpoint, three edges at each."""
    slots = [[] for _ in range(9)]
    free = []
    for a, b in diags(T):
        if a < 3:
            slots[b].append(a)
        else:
            free.append((a, b))

    def go(k):
        if k == len(free):
            assert all(len(p) == 3 for p in slots[3:])
            yield tuple(tuple(p) for p in slots[3:])
            return
        a, b = free[k]
        for i, j in ((a, b), (b, a)):
            if len(slots[i]) >= 3:
                continue
            slots[i].append(j)
            yield from go(k + 1)
            slots[i].pop()

    yield from go(0)


def forests(T, mate, sigma, rows):
    E = diags(T)
    for p in rows:
        s0 = sigma * sign([E.index(chord((i + 3, k))) for i, a in enumerate(p) for k in a])
        choices = []
        for i, a in enumerate(p):
            incoming = tuple(k + 3 for k, g in enumerate(p) if i + 3 in g)
            choices.append(incoming + (i + 3,) if mate[i] in a else (mate[i],))
        for f in product(*choices):
            roots = {i for i, v in enumerate(f) if i + 3 == v}
            reached = list(roots)
            for i in reached:
                reached.extend(v for v, k in enumerate(f) if i + 3 == k and v != i)
            if len(reached) < 6:
                continue
            assert len(set(reached)) == 6
            s = s0
            triples = []
            for i, x in enumerate(f):
                w = [x, *p[i]]
                u = w.index(mate[i])
                del w[u]
                s *= (-1) ** (1 + u) * sign(w)
                triples.append(tuple(sorted(w)))
            yield roots, s, tuple(triples), [a - 3 for a in f]


def interiors(T):
    G = set(diags(T)) | {(0, 1), (0, 2), (1, 2)}
    for a, _ in separators(T):
        V = set(range(9)) - set(a)
        W = V & {0, 1, 2}
        while True:
            U = {v for e in G if W & set(e) for v in e if v in V}
            if U <= W:
                break
            W |= U
        yield {i - 3 for i in V - W}


def patterns(T, mate, sigma, rows, inside):
    # At leading order the active labels are a union of matched pairs.
    possible = [set(range(6))]
    for V in inside:
        if all(mate[i] - 3 in V for i in V):
            possible.extend([A - V for A in possible if V < A])
    distinct = set()
    count = 0
    for roots, s, v, parents in forests(T, mate, sigma, rows):
        count += 1
        for active in possible:
            if all(parents[i] in active for i in active):
                survivors = roots & active
                if len(survivors) == 1:
                    distinct.add((next(iter(survivors)), s, v))
    return count, sorted(distinct)


def write_rows(out):
    pairs = [
        p
        for p in permutations(range(6))
        if p[0] < p[2] < p[4] and all(p[i] < p[i + 1] for i in (0, 2, 4))
    ]
    assert len(pairs) == 15
    print(*(i + 1 for p in pairs for i in p), file=out)
    total = terms = tests = 0
    for T in tri(6):
        G = set(diags(T))
        opts = [p for p in pairs if all((3 + p[k], 3 + p[k + 1]) in G for k in (0, 2, 4))]
        if not opts:
            continue
        print(len(opts), *[j for a in T for j in a], file=out)
        sigma = orientation(T)
        rows = list(assignments(T))
        inside = list(interiors(T))
        for m in opts:
            mate = [3 + m[m.index(i) ^ 1] for i in range(6)]
            count, lines = patterns(T, mate, sigma, rows, inside)
            total += 1
            terms += count
            tests += len(lines)
            print(*m, len(lines), file=out)
            for who, sg, v in lines:
                print(who, sg, *[a for t in v for a in t], file=out)
    assert (total, terms) == (6670, 79966)
    return total, terms, tests


def pair_bound():
    # Upper bound on E[(2/pi arcsin sqrt(ab))^2].
    # For k>K sum the arcsin-square coefficients by normalization.
    K, N = 36, 256
    pi = Q(314159, 100000)
    assert (
        16 * sum(Q((-1) ** i, (2 * i + 1) * 5 ** (2 * i + 1)) for i in range(6)) - Q(4, 239)
        > pi
    )
    head = Q()
    coeff = Q()
    for k in range(1, K + 1):
        s = sum(Q(m - k + 1, (m * (m + 1) * (m + 2)) ** 2) for m in range(k, N + 1))
        w = Q(2 * 4**k, k * k * comb(2 * k, k))
        coeff += w
        head += w * 4 * k * k * (s + Q(1, 4 * N**4))
    tail = 4 * K * K * (s + Q(1, 4 * N**4))
    v = tail + (head - coeff * tail) / pi**2
    assert head > coeff * tail and v < Q(615, 10000)
    return v


def run():
    shapes = trees(6)
    reps = sorted(set(can(t) for t in shapes))
    costs = list(map(int, (HERE / "matching.txt").read_text().split()))
    rank, areas, prices = costs[:720], costs[720:731], dict(zip(reps, costs[731:], strict=True))
    rank_avg = Q(sum(rank), 720)
    area_avg = sum(x * y for x, y in zip(areas, laws(6), strict=True))
    tree_avg = 720 * sum(pr(t) * prices[can(t)] for t in shapes)
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "matching"
        inp = Path(temp) / "input"
        with inp.open("w") as out:
            print(*rank, *areas, file=out)
            for t in shapes:
                print(code(t), prices[can(t)], file=out)
            total, terms, tests = write_rows(out)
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
                str(HERE / "matching.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with inp.open() as stream:
            n, orbits, largest, gap = map(
                int, subprocess.check_output([exe], stdin=stream, text=True).split()
            )
    assert orbits == 55239
    mean = (rank_avg + area_avg + tree_avg + Q(gap, 6)) / 100
    moment = pair_bound()
    assert mean > 0 and mean * 15 * moment**3 < Q(17, 10) ** 2
    return dict(
        disk_matchings=total,
        forest_terms=terms,
        tests=tests,
        labelled_candidates=n,
        orbits=orbits,
        largest_square_sum=largest,
        gap=gap,
        prices=list(map(str, (rank_avg, area_avg, tree_avg))),
        mean_square_sum_bound=str(mean),
        pair_moment_ceiling_1e9=-((-moment * 10**9) // 1),
        matching_upper="17/10",
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
