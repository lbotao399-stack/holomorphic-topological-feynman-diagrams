"""All multiplicities on the two-center trees in the planar sixth mean."""

import json
import subprocess
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
from matching import assignments, forests, interiors
from tri import diags, orientation, sign, tri
from ternary import trees, can, code, pr, laws

from star_bounds import second_moment

from math import comb, factorial, lcm, prod, isqrt
from functools import cache
from paths import root, ceilfrac

HERE = Path(__file__).resolve().parent


def checks(T, edges, center, mate, rows, sigma, known):
    tests = set()
    for a, b in edges:
        if 3 + center not in (a, b):
            continue
        mate[center] = a + b - 3 - center
        deck = set()
        for roots, s, v, parents in forests(T, mate, sigma, rows):
            if roots != {center}:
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


def emit(out, r):
    opts = [
        m
        for m in permutations(range(6))
        if list(m[2 : 2 + r]) == sorted(m[2 : 2 + r])
        and list(m[2 + r :]) == sorted(m[2 + r :])
        and (r != 2 or m[0] < m[1])
    ]
    assert len(opts) == (120 if r == 1 else 90)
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
            if m[1] not in graph[m[0]]:
                continue
            if any(j not in graph[m[0]] for j in m[2 : r + 2]):
                continue
            if any(j not in graph[m[1]] for j in m[r + 2 :]):
                continue
            for p in range(2):
                center = m[p]
                if any(center not in b for b in blocks):
                    continue
                if any(len(graph[j]) < 4 for j in m if j != center):
                    continue
                plans.append((m, p))
        if not plans:
            continue
        rows = list(assignments(T))
        sigma = orientation(T)
        known = {tuple(sorted(t)): sign(t) for t in T}
        known[0, 1, 2] = 1
        for i in range(3, 9):
            known.update({(0, 1, i): 1, (0, 2, i): -1, (1, 2, i): 1})
        records = []
        for m, p in plans:
            pivot = m[p]
            choices = [None] * 6
            for k, j in enumerate(m[2:]):
                choices[j] = m[int(k >= r)] + 3
            for i in (pivot, *(m[r + 2 :] if p == 0 else m[2 : r + 2])):
                choices[m[1 - p]] = 3 + i
                test = checks(T, edges, pivot, choices, rows, sigma, known)
                if test is not None:
                    records.append((m, p, test))
        if records:
            counted += len(records)
            print(len(records), *[j for t in T for j in t], file=out)
            for m, p, test in records:
                print(*m, p, len(test), file=out)
                for group in test:
                    print(len(group), file=out)
                    for s, v in group:
                        print(s, len(v), *[j for t in v for j in t], file=out)
    print(0, file=out)
    return counted


SCALE = 10**20
mu = [None, Q(1, 4), Q(4, 15), Q(2, 3)]
D = [None, Q(1, 3), Q(51506, 10**6), Q(6615, 10**6)]


def check():
    m = 32
    L = 2 * sum(Q(1, 3 ** (2 * i + 1) * (2 * i + 1)) for i in range(m))
    U = L + Q(3, 3**65)
    assert (4 * U - 2) / 15 < D[2]
    assert 0 < -Q(253, 1575) + 44 * U / 175 < mu[2] * (4 * L - 2) / 15
    assert second_moment(3) * 256 / Q(355, 113) ** 2 < D[3]


@cache
def profile(r):
    m = 4 - r
    h = min(m, 2)
    # Upper comparison density, degree m+1.
    f = [Q(2 * (m + 2) * comb(m + 1, i) * (-1) ** i, 3) for i in range(m + 2)]
    f[h] += Q((h + 1) * (h + 2), 3)
    f[h + 1] -= Q((h + 1) * (h + 2), 3)
    assert sum(t / (i + 1) for i, t in enumerate(f)) == 1
    # Decrease via Bernstein coefficients of derivative.
    a = [(i + 1) * t for i, t in enumerate(f[1:])]
    for x, y in zip([0, Q(1, 2), Q(2, 3)], [Q(1, 2), Q(2, 3), 1]):
        for j in range(m + 1):
            c = sum(
                a[i]
                * comb(i, k)
                * x ** (i - k)
                * (y - x) ** k
                * Q(comb(j, k), comb(m, k))
                for k in range(j + 1)
                for i in range(k, m + 1)
            )
            assert c <= 0
    weights = [
        sum(t / (i + 2) for i, t in enumerate(f)),
        sum(t / (i + 3) for i, t in enumerate(f)),
    ]
    weights += [2 * t / ((i + 1) * (i + 2) * (i + 3)) for i, t in enumerate(f)]
    den = lcm(*(q.denominator for q in weights))
    b, c, *p = [int(q * den) for q in weights]
    a = mu[r]

    def value(L, u):
        # Exact integer upper for SCALE^2 times the positive-part expectation.
        x = L * a.numerator
        y = u * a.denominator
        if x >= y:
            return -(
                (-(x * x * den - 2 * x * y * b + y * y * c)) // (den * a.numerator**2)
            )
        z = 0
        d = 1
        for t in reversed(p):
            z = x * (z + t * d)
            d *= y
        return -((-z * L * L) // (den * d))

    return value


def fine(r, n, N):
    m = 4 - r
    F = profile(r)
    G = profile(m)
    M = N * N
    ends = [M - i * i for i in range(N + 1)]

    def weights(d):
        def prim(b):
            return b**n * sum(
                Q(n * (-1) ** i * comb(d + 2, i), n + i) * b**i for i in range(d + 3)
            )

        e = [prim(Q(k, M)) for k in ends]
        return [ceilfrac((a - b) * SCALE) for a, b in zip(e, e[1:])]

    w = weights(r)
    v = weights(m)
    total = 0
    for i in range(N):
        b, B = ends[i + 1], ends[i]
        for k in range(i if r == m else 0, N):
            d, E = ends[k + 1], ends[k]
            l = SCALE - r * SCALE * b * d // (n * (M * M - b * d))
            h = SCALE - m * SCALE * b * d // (n * (M * M - b * d))
            if min(l, h) <= 0:
                continue
            g = M * M - B * E
            assert g > 0
            u = r * SCALE * b * (M - E) * M // (n * (M - b) * (M * M - b * E))
            q = m * SCALE * d * (M - B) * M // (n * (M - d) * (M * M - d * B))
            a = 1 + isqrt(F(l, u) * G(h, q))
            total += -((-(2 if r == m and i != k else 1) * w[i] * v[k] * a) // (g * g))
    return Q(total * M**4, SCALE**4) * D[r] * D[m]


def coefficient(k):
    return Q(355, 226) * (2 * k + 1) * Q(comb(2 * k, k), 4**k)


def rough(r, n):
    m = 4 - r
    K = 1024
    ps = [
        prod(range(j, j + r + 3)) * prod(range(j, j + m + 3)) for j in range(n, n + K)
    ]
    w = sum(-((-(i + 1) * SCALE**2) // p) for i, p in enumerate(ps))
    return (
        D[r]
        * D[m]
        * n
        * n
        * factorial(r + 2)
        * factorial(m + 2)
        * (Q(w, SCALE**2) + Q(1, 8 * (n + K - 1) ** 8))
    )


def moments(r, N=288, Z=8):
    check()
    bound = Q(0)
    vals = []
    for k in range(2 - r, 401):
        n = 2 * k + r - 1
        a = fine(r, n, N) if k <= Z else rough(r, n)
        if k <= Z:
            vals.append(ceilfrac(a * 10**14))
        bound += coefficient(k) * root(a)
    return bound + Q(1, 6 * 20**3), vals


def run():
    costs = list(map(int, (HERE / "two_centers.txt").read_text().split()))
    shapes = trees(6)
    reps = sorted(set(can(t) for t in shapes))
    rank = costs[0]
    areas = costs[1:12]
    prices = dict(zip(reps, costs[12:], strict=True))
    area_avg = sum(x * y for x, y in zip(areas, laws(6), strict=True))
    tree_avg = 720 * sum(pr(t) * prices[can(t)] for t in shapes)
    with TemporaryDirectory() as temp:
        exe = Path(temp) / "two_centers"
        inp = Path(temp) / "input"
        with inp.open("w") as out:
            print(*([rank] * 720), *areas, file=out)
            for t in shapes:
                print(code(t), prices[can(t)], file=out)
            counts = [emit(out, r) for r in (1, 2)]
        # Share orientation, tree and leaf tests with the path calculation.
        for source, heading, marker in [
            ("ternary.cpp", "ternary-checks.hpp", "int main()"),
            ("paths.cpp", "two-centers-hulls.hpp", "long long test"),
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
                str(HERE / "two_centers.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with inp.open() as stream:
            *vals, N, gap = map(
                int, subprocess.check_output([exe], stdin=stream, text=True).split()
            )
    assert counts == [9762, 6327] and vals == [384980, 20422, 261390, 21950]
    assert N == 55239 and gap == 0
    mean = (rank + area_avg + tree_avg + Q(gap, 6)) / 1000
    assert 0 < mean < 9720
    detail = []
    ceilings = []
    for r in (1, 2):
        bound, v = moments(r)
        detail.append(v)
        ceilings.append(ceilfrac(bound * 10**9))
    x, y = [Q(a, 10**9) for a in ceilings]
    upper = Q(37, 50)
    assert mean * (60 * x * x + 30 * y * y) / 256 < upper**2
    residual = Q(33756543083, 15445382400) - upper
    assert residual > Q(36, 25)
    return dict(
        layouts=counts,
        assignments=vals[::2],
        maxima=vals[1::2],
        orbits=N,
        gap=gap,
        prices=list(map(str, (rank, area_avg, tree_avg))),
        weighted_mean_square_sum=str(mean),
        moment_ceilings_1e14=detail,
        series_ceilings_1e9=ceilings,
        joint_signed_upper=str(upper),
        remaining_threshold=str(residual),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
