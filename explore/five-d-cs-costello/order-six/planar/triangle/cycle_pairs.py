"""All multiplicities on a six-label path and the two disconnected five-edge supports."""

from fractions import Fraction as Q
from math import comb
import subprocess
from tempfile import TemporaryDirectory
from pathlib import Path
import json
from flint import fmpz, fmpz_mat
from ternary import trees, can, code, pr, laws
from matching import assignments, forests, interiors
from tri import diags, orientation, sign, tri

from itertools import permutations, product
from functools import cache

HERE = Path(__file__).resolve().parent


def emit(out, kind):
    square = kind == 4
    path = kind == 6
    opts = [m for m in permutations(range(6)) if m[4] < m[5]]
    if path:
        opts = [m for m in permutations(range(6)) if m[0] < m[5]]
        targets = [(1,), (0, 2), (1, 3), (2, 4), (3, 5), (4,)]
    elif square:
        # Four consecutive pivot choices in each of 45 placements.
        opts = [m for m in opts if m[2] < m[3]]
        opts.sort(key=lambda m: (sorted([sorted(m[:2]), sorted(m[2:4])]), m[4:], m[0]))
        targets = [(2, 3), (2, 3), (0, 1), (0, 1), (5,), (4,)]
    else:
        opts = [m for m in opts if m[1] < m[2]]
        targets = [(1, 2, 3), (0, 2), (0, 1), (0,), (5,), (4,)]
    edges_needed = [(i, j) for i, row in enumerate(targets) for j in row if i < j]
    assert len(edges_needed) == 5
    assert len(opts) == (360 if path else 180)
    print(len(opts), *(j + 1 for m in opts for j in m), file=out)
    counted = 0
    for T in tri(6):
        edges = set(diags(T))
        blocks = list(interiors(T))
        graph = {
            i: {a + b - i - 6 for a, b in edges if 3 + i in (a, b)} for i in range(6)
        }
        plans = []
        for m in opts:
            if not all(m[j] in graph[m[i]] for i, j in edges_needed):
                continue
            for p in ((2, 3) if path else range(1 if square else 4)):
                center = m[p]
                inactive = set().union(*(a for a in blocks if center not in a))
                if inactive and (path or inactive != set(m[4:])):
                    continue
                active = set(m) - inactive
                if any(len(graph[j] - inactive) < 4 for j in active if j != center):
                    continue
                plans.append((m, p, active))
        if not plans:
            continue
        rows = list(assignments(T))
        sigma = orientation(T)
        known = {tuple(sorted(t)): sign(t) for t in T}
        known[0, 1, 2] = 1
        for i in range(3, 9):
            known.update({(0, 1, i): 1, (0, 2, i): -1, (1, 2, i): 1})

        @cache
        def check(center, choices, active):
            inactive = set(range(6)) - active
            mate = list(choices)
            tests = set()
            for other in graph[center]:
                if other in inactive:
                    continue
                mate[center] = other + 3
                deck = set()
                for roots, s, v, parents in forests(T, mate, sigma, rows):
                    if roots & active != {center} or not all(
                        parents[j] in active for j in active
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
                    tests.add(tuple(sorted(deck)))
            return tuple(sorted(tests))

        records = []
        for m, p, active in plans:
            inactive = set(m) - active
            pivot = m[p]
            choices = [None] * 6
            for g in product(*[targets[i] if i != p else [i] for i in range(6)]):
                for j in range(6):
                    choices[m[j]] = 3 + m[g[j]]
                test = check(pivot, tuple(choices), frozenset(active))
                if test is not None:
                    records.append((m, p, g, int(bool(inactive)), test))
        if records:
            counted += len(records)
            print(len(records), *[j for t in T for j in t], file=out)
            for m, p, g, inserted, test in records:
                print(*m, p, inserted, *g, len(test), file=out)
                for group in test:
                    print(len(group), file=out)
                    for s, v in group:
                        print(s, len(v), *[j for t in v for j in t], file=out)
    print(0, file=out)
    return counted


S = 10**46


def ceiling(x):
    return -((-x.numerator) // x.denominator)


def root(a, n):
    return Q(int(fmpz(a.numerator * S**n // a.denominator).root(n)) + 1, S)


def J(q):
    return root(Q(1, 5) ** (q - 2) * Q(61396825, 10**9), q)


@cache
def radial(d, q):
    p = Q(q, 2 * q - 2)
    x = d * p
    if x > 100:
        return 2 * (1 + x / 4) / ((1 + x) * (2 + x))
    a, b = x.numerator, x.denominator
    N = 1024
    C = (a * (a + b) * (a + 2 * b)) ** 2
    v = 0
    for k in range(N):
        w = a + b * k
        den = (w * (w + b) * (w + 2 * b)) ** 2
        v += -((-(k + 1) * C * S * S) // den)
    v = Q(v, S * S) + Q(C, 2 * b * b * (a + b * (N - 1)) ** 4)
    return 2 * root(v, 2) / ((1 + x) * (2 + x))


@cache
def fixed_weight(d, q):
    return ceiling(S * root(radial(d, q) ** (q - 1), q) / d)


def weight(d, q):
    shift = max(0, d.bit_length() - 9)
    return fixed_weight((d >> shift) << shift, q)


def block(q, kind, K=100, ratio=6):
    assert q >= 4
    n = 2**64
    bins = []
    i = 0
    while i < n:
        j = i + 1 if i < K else min(n, i + (i // ratio))
        bins.append((i, j))
        i = j
    # one-based indices i+1 through j in each block
    A = []
    B = []
    for i, j in bins:
        if i < K:
            A.append((2 * i + 1) * Q(comb(2 * i, i), 4**i))
            B.append(Q(4**j, comb(2 * j, j)))
        else:
            A.append((j - i) * root(Q((2 * j - 1) ** 2, 3 * j - 2), 2))
            B.append(2 * (j - i) * root(Q(j), 2))
    D = [2 * i + 1 for i, _ in bins]
    assert (2 * K + 1) * q > 100 * (2 * q - 2)
    f = [ceiling(w * weight(d, q)) for d, w in zip(D, A)]
    rem = 32 * S // 2**16 + 1
    DD = Q(sum(f) + rem, S)

    @cache
    def pendant(s):
        return sum(w * weight(d + s, q) for w, d in zip(f, D)) + rem * weight(
            2 * n + 1 + s, q
        )

    def matrix(P, Q, even=False, hub=False):
        out = []
        for k, i in enumerate(D):
            row = []
            for l, j in enumerate(D):
                d = i + j
                if hub:
                    v = pendant(d + 2 * even)
                    row.append(ceiling(root(P[k] * Q[l], 2) * v / S))
                else:
                    row.append(ceiling(root(P[k] * Q[l], 2) * weight(d + 1, q)))
            out.append(row)
        return fmpz_mat(out)

    M = matrix(A, B)

    def h2(C):
        return Q(int(sum(x * x for x in C.entries())), S * S)

    h = h2(M)
    tail = Q(64, 2**32)
    G = M * M.transpose()
    if kind == 6:
        # Product of four kernels with two odd endpoint factors.
        v = fmpz_mat([[ceiling(root(w, 2) * weight(d, q))] for d, w in zip(D, A)])
        tail_v = Q(16, n * n)
        vv = h2(v) + tail_v
        err = 3 * tail * vv * (h + tail) + 2 * root(tail_v * vv, 2) * (h + tail) ** 2
        val = h2(G * v) / S**4 + err
        return len(bins), val, Q(200000, 314159) ** 3 * 360 * val
    if kind == 4:
        val = h2(G) / S**2 + 4 * tail * (h + tail)
        return len(bins), val, 2 * Q(200000, 314159) ** 2 * J(q) * 45 * val
    vals = []
    for even in [0, 1]:
        H = matrix(B, B, True, True) if even else matrix(A, A, False, True)
        F = M.transpose() * M if even else G
        t = Q(int(sum(r * s for r, s in zip(H.entries(), F.entries()))), S**3)
        err = tail * (root(h2(H) + DD**2 * tail, 2) + 2 * DD * root(h + tail, 2))
        vals.append((t + err) * Q(200000, 314159) ** (1 + even))
    return len(bins), sum(vals), sum(vals) * J(q) * 180


def data(out, kind):
    costs = list(
        map(
            int,
            (HERE / f"cycle_pairs{kind}.txt").read_text().split(),
        )
    )
    reps = sorted(set(can(t) for t in trees(6)))
    rank = costs[0]
    areas = costs[1:12]
    prices = dict(zip(reps, costs[12:], strict=True))
    area_avg = sum(x * y for x, y in zip(areas, laws(6), strict=True))
    tree_avg = 720 * sum(pr(t) * prices[can(t)] for t in trees(6))
    print(*([rank] * 720), *areas, file=out)
    for t in trees(6):
        print(code(t), prices[can(t)], file=out)
    return rank, area_avg, tree_avg


def compile_program(base):
    a = (HERE / "ternary.cpp").read_text().split("int main()")[0]
    (base / "ternary-checks.hpp").write_text(a)
    u, v = (HERE / "paths.cpp").read_text().split("int main()")
    pre = u.split("struct Cand")[0].replace(
        "constexpr int N = ORBITS;", "constexpr int N = 512;"
    )
    sweep, positions = v.split("  int nb = 0;")
    positions = positions.split("  assert(nb == N);")[0].split(
        "for (U mm : key_list) {"
    )[1]
    # Reuse the original orbit and price sweep. Load 512 chambers at a time.
    (base / "cycle-checks.hpp").write_text(
        "#include <climits>\n"
        + pre
        + "vector<Key> init()"
        + sweep
        + "  return key_list;\n}\n"
        "void load(vector<Key> const &keys, int lo){\n"
        "  for(auto &a:s) for(auto &b:a) for(auto &c:b)c.reset();\n"
        "  int nb=0; for(int l=lo;l<min(ORBITS,lo+N);l++){U mm=keys[l];\n"
        + positions
        + "  start();\n}\n"
    )
    exe = base / "count"
    subprocess.run(
        [
            "g++",
            "-I",
            str(base),
            "-I",
            str(HERE),
            "-O3",
            "-std=c++17",
            "-fsanitize=signed-integer-overflow",
            "-fno-sanitize-recover=all",
            str(HERE / "cycle_pairs.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    return exe


def run(base, exe, kind, power, unit):
    inp = base / "input"
    with inp.open("w") as out:
        prices = data(out, kind)
        print(kind, power, unit, file=out)
        count = emit(out, kind)
    assert count == {4: 38460, 3: 162459, 6: 110124}[kind]
    with inp.open() as stream:
        maximum, n, gap = map(
            int, subprocess.check_output([exe], stdin=stream, text=True).split()
        )
    assert n == 55239 and gap == 0
    return receipt(kind, power, unit, prices, count, maximum)


def receipt(kind, power, unit, prices, count, maximum):
    avg = unit * sum(prices)
    chamber = root(avg / {4: 45, 3: 180, 6: 360}[kind], power)
    bins, tr, u = block(power, kind)
    return dict(
        layouts=count,
        maximum=maximum,
        orbits=55239,
        gap=0,
        prices=list(map(str, prices)),
        power=power,
        unit=unit,
        mean_upper=str(avg),
        bins=bins,
        chamber_ceiling_1e12=ceiling(chamber * 10**12),
        trace_ceiling_1e12=ceiling(tr * 10**12),
        coefficient_ceiling_1e12=ceiling(u * 10**12),
        upper_1e8=ceiling(u * chamber * 10**8),
    )


def main():
    import argparse

    family = {
        "square": (4, 6, 10**6),
        "triangle": (3, 6, 10**6),
        "path": (6, 5, 10**6),
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--family", choices=family, help="replay only one family")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        base = Path(tmp)
        exe = compile_program(base)
        result = {
            name: run(base, exe, *settings)
            for name, settings in family.items()
            if args.family in (None, name)
        }
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
