"""Polarize the two-disk counterterm and integrate it at every theta root."""

import json
import sys
from contextlib import contextmanager
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "small-matrices"))
import replay as ward

original = ward.hexagon


@cache
def closed(n, r, k):
    """2 x 6! times the polarized closed bracket in the channel k+(6-k)."""
    if k not in (1, 2, 3):
        raise ValueError
    value = 0
    for subset in combinations(range(6), k):
        rest = tuple(j for j in range(6) if j not in subset)
        value = value + ward.trace(n, r, subset) * ward.trace(n, r, rest)
    return (-1) ** (k + 1) * (2 if k < 3 else 1) * comb(6, k) * value


@contextmanager
def use_tensor(tensor):
    previous = ward.hexagon
    ward.hexagon = tensor
    try:
        yield
    finally:
        ward.hexagon = previous


def calculate():
    rows = json.loads((HERE.parent / "small-matrices/results.json").read_text())
    currents = ward.ck.alternating(ward.ins.waves())
    terms = ward.ins.terms
    ward.ins.terms = cache(terms)
    try:
        for n in (2, 3, 4):
            for r in (2, 3):
                complete = original(n, r) + sum(closed(n, r, k) for k in (1, 2, 3))
                assert (complete == 2 * n * ward.trace(n, r, tuple(range(6)))).all()
        table = []
        for j, (th, r, _, aut) in enumerate(ward.ins.rooted()):
            row = []
            for k in (1, 2, 3):
                with use_tensor(lambda n, m, k=k: closed(n, m, k)):
                    values = [
                        ward.coefficient(n, th, r, aut, currents) for n in (2, 3, 4)
                    ]
                # A whole trace can be a spectator at the two-trace vertex.
                # This allows a quadratic term in the superdimension.
                z = (values[2] - 2 * values[1] + values[0]) / 2
                b = values[1] - values[0] - 5 * z
                a = values[0] - 2 * b - 4 * z
                row.append((a, b, z))
            assert row[0] == (0, 0, 0)
            assert row[2][2] == 0
            # At rank two the double-trace tensor is -15/16 of O_1 on sl_2.
            total = sum(a + 2 * b + 4 * z for a, b, z in row)
            assert total == -F(15, 16) * F(rows[0]["theta_roots"][j])
            table.append(row)
            print(*th.pqr, r, *(str(x) for block in row[1:] for x in block), flush=True)
        assert len(table) == 17
        totals = []
        for i in (0, 1, 2):
            a, b, z = (sum(row[i][k] for row in table) for k in range(3))
            totals.append((a, b, z))
            print("closed", i + 1, 5 - i, "constant", a, "linear", b, "quadratic", z)
        print("balanced closed", sum(a for a, b, z in totals))
        for n, ref in zip((2, 3, 4), rows, strict=True):
            val = sum(a + n * b + n * n * z for a, b, z in totals)
            print("rank", n, "Q2 closed", val, "Q2 residual", F(ref["Q2_O1"]) + val)
    finally:
        ward.hexagon = original
        ward.ins.terms = terms


if __name__ == "__main__":
    calculate()
