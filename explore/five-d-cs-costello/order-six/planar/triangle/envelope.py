"""Integer sweep verification and the eleven exact chamber averages."""

from itertools import combinations, permutations
from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import subprocess
import json
from tempfile import TemporaryDirectory

from tri import diags, sign, tri
from support import classification

HERE = Path(__file__).resolve().parent


def specifications():
    triples = list(combinations(range(8), 3))

    def code(t):
        if 8 in t:
            while t[-1] != 8:
                t = t[1:] + t[:1]
            return 0 if t[0] < t[1] else None
        return (triples.index(tuple(sorted(t))) + 1) * sign(t)

    active = 0
    records = []
    for t in tri(6):
        if classification(t) in ("multiple", "fixed", "even"):
            continue
        active += 1
        neighbors = [{j for i, j in diags(t) if i == k} for k in range(3)]
        assert len(neighbors[0] & neighbors[1]) == 1
        weight = len(neighbors[1] - neighbors[0])
        assert weight > 0
        for p in permutations(range(1, 7)):
            labels = [0, 7, 8, *p]
            tests = [code(tuple(labels[a] for a in u)) for u in t]
            if None not in tests:
                records.append([weight, *filter(bool, tests), 0])
    assert active == 97
    return records


def mean(a, k):
    if a == 2:
        return Q(2, (k + 1) * (k + 2))
    if a == 1:
        return Q(8, (k + 1) * (k + 2) ** 3)
    assert a == 0
    return Q(96, (k + 1) * (k + 2) * (2 * k + 6)) * sum(
        Q(
            factorial(k + 2 - p) * factorial(k + 1),
            factorial(2 * k + 4 - p) * (p + 1) * (k + 2 - p),
        )
        for p in range(k + 2)
    )


def run():
    records = specifications()
    certificate = (HERE / "prices.txt").read_text()
    entries = list(map(int, certificate.split()))
    assert len(entries) == 731
    ranks, areas = entries[:720], entries[720:]
    args = certificate + "\n" + "".join(" ".join(map(str, t)) + "\n" for t in records)
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "sweep"
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(HERE / "envelope.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        out = subprocess.run(
            [str(exe)], input=args, text=True, check=True, capture_output=True
        ).stdout
    seven, eight, compatible, orbits, gap = map(int, out.split())
    assert (seven, eight, compatible, orbits) == (24698, 330948, 2930040, 55239)
    counts = [
        comb(3, a) * comb(6, 3 - a) * comb(3 + a, k) * mean(a, k)
        for a in range(3)
        for k in range(1, 4 + a)
        if (a, k) != (2, 1)
    ]
    total = Q(sum(ranks), 720) + sum(x * y for x, y in zip(areas, counts, strict=True)) + Q(gap, 6)
    bound = total / (10000 * 64 * 720)
    assert 0 < bound < Q(4833, 10**6)
    low = json.loads((HERE / "low.json").read_text())
    a, b = map(Q, low["k6_minus_T6_over_six"])

    def pi(n):
        return 4 * sum(
            Q((-1) ** i, (2 * i + 1) * u ** (2 * i + 1)) for i in range(n) for u in (2, 3)
        )

    lo = a + b * pi(20) ** 2 - bound
    hi = a + b * pi(21) ** 2 + bound
    assert b > 0 and Q(-1, 202) < lo < hi < Q(1, 211)
    return dict(
        tests=len(records),
        seven=seven,
        eight=eight,
        compatible_orders=compatible,
        orbits=orbits,
        means=list(map(str, counts)),
        max_gap=gap,
        mean_score_bound=str(total / 10000),
        T6_over_six_bound=str(bound),
        k6_top_bracket=["-1/202", "1/211"],
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
