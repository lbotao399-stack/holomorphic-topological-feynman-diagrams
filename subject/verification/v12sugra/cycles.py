"""Exact current insertions on the conserving sixty-polarization test."""

import json
import subprocess
import sys
from fractions import Fraction
from itertools import product
from math import comb, factorial
from random import Random

from weights import THIRD

# Coefficients in mask order. These define a test, independently of both graphs.
WEIGHTS = (
    7,
    -1,
    3,
    -8,
    1,
    -2,
    7,
    9,
    -7,
    14,
    -4,
    7,
    -7,
    8,
    -3,
    -5,
    -1,
    4,
    -13,
    -6,
    -3,
    -2,
    2,
    0,
    16,
    -15,
    -7,
    13,
    -13,
    9,
    1,
    -10,
    -3,
    -10,
    3,
    9,
    -3,
    0,
    -9,
    1,
    -12,
    -3,
    -2,
    1,
    14,
    -16,
    -1,
    10,
    -11,
    -4,
    0,
    9,
    4,
    -3,
    -11,
    11,
    0,
    2,
    -6,
    -9,
    7,
    -16,
    12,
    5,
)
ORDINARY = ((1, 0, 0), (0, 1, 0), (0, 0, -1), (0, 1, 1), (-1, -1, 0), (-1, 0, -1))
MARK = tuple(-sum(p) for p in zip(*ORDINARY))
assert MARK == (1, -1, 1)
EX = (1, 0, 0, 0, 0)
EY = (0, 1, 0, 0, 0)


def polarization(mask):
    result = []
    for i, p in enumerate(ORDINARY):
        r = next(j for j, v in enumerate(p) if v)
        s = (r + 1 + ((mask >> i) & 1)) % 3
        u = [0] * 3
        u[s] = 1
        u[r] = -p[s] * p[r]
        result.append(tuple(u))
    return result


def waves(a, mask):
    p = (EX, EY, (a, 0, *MARK), *((0, 0, *p) for p in ORDINARY))
    u = (EY, (-1, 0, 0, 0, 0), EY, *((0, 0, *x) for x in polarization(mask)))
    return tuple(zip(p, u))


def random_test(rng, n):
    result = []
    for _ in range(n):
        while True:
            p = [rng.randint(-1, 1) for _ in range(5)]
            q = [rng.randint(-1, 1) for _ in range(5)]
            v = [
                sum(x * y for x, y in zip(p, p)) * z
                - sum(x * y for x, y in zip(p, q)) * w
                for z, w in zip(q, p)
            ]
            if any(v) and max(map(abs, v)) <= 3:
                result.append((p, v))
                break
    return result


def encoded(test):
    return " ".join(
        str(x) for x in [len(test)] + [v for row in test for vec in row for v in vec]
    )


def planar_factor():
    # Expand minus the invariant cubic, quadratic and linear powers of
    # three alternating pairings against the sextic. The contraction is
    # the sixth transvectant normalized by its pure x^6, y^6 value.
    total = Fraction()
    entries = {}
    for i, j, k in product(range(4), range(3), range(2)):
        h = i + j + k
        weight = -((-1) ** h) * comb(3, i) * comb(2, j)
        entries[k, 3 - i, h, 2 - j] = weight
        total += weight * Fraction((-1) ** h, comb(6, h))
    assert len(entries) == 24 and entries[min(entries)] == 1 and total == -7
    return total * factorial(3) * factorial(6) * factorial(2)


def evaluate(solver):
    certificate = json.loads((THIRD / "result.json").read_text())
    rows = certificate["primitive"]
    denominator = certificate["denominator"]
    data = [f"{len(rows)} {denominator}"] + [" ".join(map(str, row)) for row in rows]
    start = len(data)
    rng = Random(6103)
    total = 102
    data.extend(encoded(random_test(rng, 7)) for _ in range(total))
    data.extend(encoded(random_test(rng, 6)) for _ in range(96))
    chosen = [mask for mask, w in enumerate(WEIGHTS) if w]
    for m in chosen:
        data.extend(encoded(waves(a, m)) for a in (0, 1))
    lines = subprocess.check_output(
        [solver], input="\n".join(data) + "\n", text=True
    ).splitlines()
    trials = [tuple(map(int, s.split())) for s in lines[:total]]
    assert sum(map(any, trials)) > 0
    print("Checks of dP = j composed with j", len(trials), "first numerator", trials[0])
    for expected, s in zip((74, 358), lines[-2:]):
        n, count, rank, columns = map(int, s.split())
        assert rank == expected
        print(
            "Arity",
            n,
            "tests",
            count,
            "invariant columns",
            columns,
            "rank mod 1009",
            rank,
        )
    raw = [tuple(map(int, s.split())) for s in lines[total:-2]]
    diffs = [
        [y - x for x, y in zip(lhs, rhs)]
        for lhs, rhs in zip(raw[::2], raw[1::2], strict=True)
    ]
    # Compare all 120 separate values only after constructing both compositions.
    assert diffs == certificate["cycles"][0]["terms"]
    values = [
        Fraction(sum(WEIGHTS[m] * z for m, z in zip(chosen, col)), denominator)
        for col in zip(*diffs)
    ]
    assert values == [-128, Fraction(928, 5)]
    planar = planar_factor()
    pairing = -planar * sum(values)
    assert pairing == 252 * 24**3
    print("Sixty insertions, P after j", values[0], "j after P", values[1])
    print("Cycle multiplier", planar, "mixed bracket", pairing)

    # Recompute the same observables from the one-potential sector
    # of the full constant-form Ward solution on exactly the same tests.
    full = json.loads((THIRD / "constant-forms/ward.json").read_text())
    ids = full["rank_certificates"][6]["basis"]
    solution = full["positive_current_primitive"][0]
    assert solution["vectors"] == 6 and solution["forms"] == 1 and len(ids) == 67
    den = solution["denominator"]
    other = [f"{-len(ids)} {den}"] + [
        f"{i} {value}" for i, value in zip(ids, solution["numerators"], strict=True)
    ]
    lines = subprocess.check_output(
        [solver], input="\n".join(other + data[start:]) + "\n", text=True
    ).splitlines()
    for s, t in zip(lines[:total], trials, strict=True):
        assert [Fraction(v, den) for v in map(int, s.split())] == [
            Fraction(x, denominator) for x in t
        ]
    raw = [tuple(map(int, s.split())) for s in lines[total:]]
    diffs = [
        [y - x for x, y in zip(lhs, rhs)]
        for lhs, rhs in zip(raw[::2], raw[1::2], strict=True)
    ]
    values = [
        Fraction(sum(WEIGHTS[m] * z for m, z in zip(chosen, col, strict=True)), den)
        for col in zip(*diffs)
    ]
    print(
        "Ward solution P after j",
        values[0],
        "j after P",
        values[1],
        "mixed bracket",
        -planar * sum(values),
    )
    assert values == [-128, Fraction(928, 5)]
    assert pairing == -planar * sum(values)


if __name__ == "__main__":
    evaluate(sys.argv[1])
