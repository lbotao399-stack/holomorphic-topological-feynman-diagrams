"""Exact full half self-bracket on five vectors and seven forms in a four-plane."""

import json
import random
import subprocess
import sys
import tempfile
from collections import defaultdict
from fractions import Fraction
from itertools import combinations
from pathlib import Path

import flint

ROOT = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else Path(__file__).resolve().parents[2]
)
SOURCE = ROOT / "third-order/constant-forms"
ARCHIVE = json.loads((SOURCE / "ward.json").read_text())
UNIT = [tuple(int(i == j) for j in range(5)) for i in range(5)]


def total(waves):
    return tuple(map(sum, zip(*(p for p, u in waves))))


def dot(p, u):
    return sum(x * y for x, y in zip(p, u))


def test_waves(seed):
    rng = random.Random(seed)

    def p():
        return tuple(rng.choice([-1, 0, 1]) for _ in range(4)) + (0,)

    waves = []
    while len(waves) < 5:
        k = p()
        a = p()
        i = next((q for q, z in enumerate(k) if z), None)
        if i is None:
            continue
        v = tuple(a[j] * k[i] - dot(k, a) * UNIT[i][j] for j in range(5))
        if any(v):
            assert not dot(v, k) and not v[-1]
            waves.append((k, v))
    while len(waves) < 11:
        k = p()
        if any(k):
            waves.append((k, UNIT[-1]))
    waves.append((tuple(-x for x in total(waves)), UNIT[-1]))
    assert flint.fmpz_mat([k for k, v in waves]).rank() == 4
    assert all(any(k) for k, v in waves) and not any(total(waves))
    return waves


def evaluate(exe, book):
    lines = []
    for f in [3, 5]:
        basis = ARCHIVE["rank_certificates"][7 - f]["basis"]
        lines.append(" ".join(map(str, [len(basis), *basis, len(book[f])])))
        for data in book[f]:
            assert len(data) == 7 and not any(total(data))
            lines.append(" ".join(str(x) for wave in data for v in wave for x in v))
    src = subprocess.check_output([exe], input="\n".join(lines) + "\n", text=True)
    rows = iter(src.splitlines())
    for f in [3, 5]:
        table = next(
            s for s in ARCHIVE["positive_current_primitive"] if s["forms"] == f
        )
        for data in book[f]:
            row = list(map(int, next(rows).split()))
            assert len(row) == len(table["numerators"])
            book[f][data] = Fraction(
                dot(row, table["numerators"]), table["denominator"]
            )
    assert not list(rows)


def compute(exe, waves):
    book = {3: {}, 5: {}}
    terms = defaultdict(list)
    for p in [3, 5]:
        q = 8 - p
        for vectors in combinations(range(5), 7 - p):
            sign = (-1) ** (sum(vectors) - len(vectors) * (len(vectors) - 1) // 2)
            for forms in combinations(range(5, 12), p - 1):
                group = vectors + forms
                first = [waves[i] for i in group]
                second = [waves[i] for i in range(12) if i not in group]
                k = total(first)
                left = []
                right = []
                for e in UNIT:
                    a = (*first, (tuple(-x for x in k), e))
                    b = ((k, e), *second)
                    book[p][a] = book[q][b] = None
                    left.append(a)
                    right.append(b)
                terms[p].append((sign, k, left, right))
    evaluate(exe, book)
    result = {}
    for p in [3, 5]:
        q = 8 - p
        z = []
        for sign, k, left, right in terms[p]:
            current = [book[p][a] for a in left]
            test = [book[q][b] for b in right]
            assert not dot(k, current)
            assert (p == 3 and not any(current[:4])) or (p == 5 and not current[4])
            z.append(sign * dot(current, test))
        result[p] = {
            "count": len(z),
            "nonzero": sum(bool(x) for x in z),
            "value": str(sum(z)),
        }
    full = sum(Fraction(s["value"]) for s in result.values())
    return result, full


def main():
    src = (
        (SOURCE / "planar-nine/evaluate.cpp")
        .read_text()
        .replace("../symbols.cpp", str(SOURCE / "symbols.cpp"))
        .replace("run<0>();run<2>();", "run<4>();run<2>();")
    )
    with tempfile.TemporaryDirectory() as build:
        cpp = Path(build) / "read.cpp"
        exe = Path(build) / "read"
        cpp.write_text(src)
        subprocess.run(
            ["c++", "-O3", "-ftrapv", "-std=c++17", cpp, "-o", exe], check=True
        )
        for seed in [149, 190]:
            waves = test_waves(seed)
            pieces, value = compute(exe, waves)
            print(
                json.dumps(
                    {
                        "seed": seed,
                        "waves": waves,
                        "channels": pieces,
                        "half": str(value),
                    }
                ),
                flush=True,
            )


if __name__ == "__main__":
    main()
