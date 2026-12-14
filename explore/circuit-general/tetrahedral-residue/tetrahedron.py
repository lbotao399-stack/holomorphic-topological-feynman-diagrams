"""Five-point determinant and the scalar weights used in the twistor contraction."""

import argparse
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, factorial, prod
from pathlib import Path
import subprocess
import sys
import tempfile

from flint import fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "nonSP/verify/full_ward"))
from wheel_residues import indices, period

EDGES = list(combinations(range(4), 2))
FIVE = list(combinations(range(5), 2))


def determinant():
    # Cut order 01,02,03,12,13,23 of the Schwinger graph.
    u, v, w, r, s, t = fmpz_mpoly_ctx.get(tuple("uvwrst")).gens()
    return (
        4 * u * v * r
        + (u + v - w) * (u + r - s) * (v + r - t)
        - u * (v + r - t) ** 2
        - v * (u + r - s) ** 2
        - r * (u + v - w) ** 2
    )


@cache
def weights(q):
    assert q >= 2
    return {tuple(map(int, a)): int(c) for a, c in (determinant() ** (q - 2)).terms()}


def zeta3(a, q):
    """Input six positive strict integer powers in lexicographic order."""
    assert sum(a) == 3 * q and len(a) == 6 and min(a) > 0 and max(a) < q
    stars = [sum(x for edge, x in zip(EDGES, a) if i in edge) for i in range(4)]
    assert max(stars) < 2 * q
    if min(stars) <= q:
        return Fraction()
    k = tuple(x - 1 for x in a)
    return Fraction(
        6 * prod(map(factorial, k)) * weights(q).get(k, 0),
        factorial(q - 1) * factorial(2 * q - 3),
    )


def population(n):
    return sum(v * comb(n + 5 - i, 5) for i, v in enumerate([1, 6, 16, 6, 1]))


def scalar_check(q):
    # Compute in both orders and compare all entries of the original table.
    trace = sha256()
    seen = vanish = 0
    for p in product(range(1, q), repeat=5):
        last = 3 * q - sum(p)
        if not 0 < last < q:
            continue
        a = (*p, last)
        try:
            hist, scale = indices(a[:3], (a[3], a[5], a[4]), q)
        except ValueError:
            continue
        c = zeta3(a, q)
        assert c == scale * dict(period(q, hist)).get(3, 0)
        seen += 1
        vanish += c == 0
        trace.update(f"{a} {c}\n".encode())
    assert seen == population(q - 2) + 4 * (3 * comb(q + 1, 5) + comb(q, 3))
    if q <= 18:
        assert vanish == seen - population(q - 2)
    return dict(q=q, strict=seen, rational=vanish, sha256=trace.hexdigest())


def zero(n, labels):
    assert len(labels) == 10 and 0 <= min(labels) <= max(labels) <= n
    assert all(
        sum(k for e, k in zip(FIVE, labels) if v in e) == 2 * n for v in range(5)
    )
    # Every finite chart must have a positive rational value.
    out = []
    for infinity in range(5):
        seq = list(combinations((v for v in range(5) if v != infinity), 2))
        powers = [1 + labels[FIVE.index(e)] for e in reversed(seq)]
        h, scale = indices(powers[:3], (powers[3], powers[5], powers[4]), n + 2)
        ((w, c),) = period(n + 2, h)
        assert w == 0 and c > 0
        out.append(str(c * scale))
    return dict(labels=labels, finite=out)


def enumerate_orbits(lines):
    counts = []
    for line in lines:
        n, all_orbits, admitted, labelled, squares, count, *digits = map(
            int, line.split()
        )
        assert len(digits) == 10 * count and n == len(counts)
        assert labelled == population(n)
        zeros = [zero(n, digits[i : i + 10]) for i in range(0, len(digits), 10)]
        counts.append(
            dict(
                q=n + 2,
                unrestricted=all_orbits,
                admissible=admitted,
                labelled=labelled,
                squares=str(squares),
                zeros=zeros,
            )
        )
    assert len(counts) == 39
    return counts


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--table", type=Path, help="reuse stdout of orbits.cpp")
    args = p.parse_args()
    if args.table:
        raw = args.table.read_text()
    else:
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "orbits"
            subprocess.run(
                [
                    "g++",
                    "-std=c++17",
                    "-O3",
                    HERE / "orbits.cpp",
                    "-lgmpxx",
                    "-lgmp",
                    "-o",
                    exe,
                ],
                check=True,
            )
            raw = subprocess.check_output([exe], text=True)
    result = dict(
        orbits=enumerate_orbits(raw.splitlines()),
        scalars=[scalar_check(q) for q in range(2, 10)],
    )
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
