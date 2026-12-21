"""Specialize the independent matrix ribbon calculation to one colour."""

import sys
from fractions import Fraction
from itertools import permutations
from math import factorial
from pathlib import Path

import sympy as sp
from flint import fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4] / "deepen/moyal"))
import boundary_coefficients as ribbon
from probe_laurent import DirichletMoments


class Terms:
    def __init__(self, value):
        self.value = value

    def items(self):
        return self.value.terms()


def handles(top):
    """Use the old colour phases and moments, with sparse powers in FLINT."""
    ring = fmpz_mpoly_ctx.get(("A", "B", "x1", "x2", "x3", "x4"))
    raw = [Fraction(0)] * (top + 1)
    for shape in ((1, 3, 3), (2, 2, 3)):
        probe = ribbon.RibbonProbe(shape, ribbon.COLLINEAR, ribbon.SINGLE)
        phases = [
            (ring.from_dict(dict(key)), w)
            for (rank, key), w in probe.phases.items()
            if rank == 0
        ]
        assert len(phases) == 40
        for n in range(top + 1):
            table = DirichletMoments(shape, n)
            poly = sum(w * q**n for q, w in phases)
            raw[n] += (
                probe.theta.prefactor
                * table.integrate(Terms(poly))
                / (4 * 2**n * factorial(n))
            )
            del poly
        print(shape, "rank-independent single-trace phases", len(phases), flush=True)

    def exponential(coefficients, rate):
        return [
            sum(
                coefficients[j] * rate ** (n - j) / factorial(n - j)
                for j in range(n + 1)
            )
            for n in range(top + 1)
        ]

    shifted = exponential(raw, Fraction(-1))
    divided = [v / (2 * (2 ** (n + 1) - 1)) for n, v in enumerate(shifted)]
    values = exponential(divided, Fraction(1, 2))
    for n, v in ribbon.genus_one(5).items():
        assert values[n] == v
    return values


def compare():
    reduced = {
        int(line.split()[0]): Fraction(line.split()[-1])
        for line in (HERE / "reduced.log").read_text().splitlines()
        if len(line.split()) == 3
    }
    high = handles(2 * max(reduced) - 1)
    print("k e power scalar Laurent coefficient normal coefficient")
    for k in range(1, max(reduced) + 1):
        n = 2 * k - 1
        value = 2 * (ribbon.disk(n) + high[n]) + 3 * ribbon.double(n) + ribbon.triple(n)
        b = (
            1536
            * Fraction(24) ** (k - 3)
            * (Fraction(k, 4**k * factorial(2 * k + 1)) + value / 4)
        )
        assert b == reduced.get(k, 0)
        print(k, n, value, b)


def parameters():
    first, second = sp.symbols("first second")
    s2 = first**2 + first * second + second**2
    s3 = -first * second * (first + second)
    for x, y, z in permutations((first, second, -first - second)):
        e2 = -y * z
        assert sp.expand(s2 - x**2 - e2) == 0
        assert sp.expand(s3 + x * e2) == 0
        # The cubic at K=1, divided by e, after hbar=4*pi^2*x.
        projected = (e2 / 8 + 13 * x**2 / 80) / 3 - x**2 / 80
        assert sp.expand(24 * projected - s2) == 0
    print("triality permutations", 6, "cubic and squared loop parameter agree")
    # Scaling by c^2=-24 s with the sum-zero eigenvalues first,second,third.
    d = -s2
    V = (3 * s3) ** 2
    assert (-24) ** 3 * s3**2 == -1536 * V
    assert 16 * 1536 * V == 1024 * 24**3 * V / (64 * 9)
    assert -24 * s2 == 24 * d


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parameters()
    compare()
