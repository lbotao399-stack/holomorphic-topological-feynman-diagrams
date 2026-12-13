"""Independent rank and dimension check using the witness data only."""

from collections import defaultdict
from fractions import Fraction
from math import factorial, prod
from pathlib import Path
from tempfile import TemporaryDirectory
import json
import subprocess

from sympy import Matrix
from sympy.utilities.iterables import partitions


def dimension(n):
    total = Fraction()
    for parts in partitions(n):
        # Newton recurrence for complete symmetric functions via power traces.
        powers = [sum(k*m for k, m in parts.items() if i % k == 0) - 1 for i in range(8)]
        h = [1]
        for i in range(1, 8):
            numerator = sum(powers[j] * h[i-j] for j in range(1, i+1))
            assert numerator % i == 0
            h.append(numerator // i)
        schur = int(Matrix([[h[3+j-i] if 3+j >= i else 0 for j in range(5)]
                            for i in range(5)]).det())
        # A length-k cycle has the virtual spin character V_k - V_(k-1) + V_0.
        spin = {0: 1}
        for k, m in parts.items():
            for _ in range(m):
                nxt = defaultdict(int)
                for u, v in spin.items():
                    for b, f in ((k, 1), (k-1, -1), (0, 1)):
                        for r in range(abs(u-b), u+b+1):
                            nxt[r] += f*v
                spin = nxt
        centralizer = prod(k**m * factorial(m) for k, m in parts.items())
        total += Fraction(schur * spin[0] * (-1)**(n-sum(parts.values())), centralizer)
    assert total.denominator == 1
    return int(total)


def flatten(x):
    if isinstance(x, int):
        yield x
    else:
        for u in x:
            yield from flatten(u)


def inputs(test):
    n = test["arity"]
    size = len(test["waves"])
    assert n in (9, 10) and len(test["colours"]) == n+1
    assert size == len(test["minor_products"])
    for c in test["minor_products"]:
        assert len(c) == 3 and all(len(s) == 5 for s in c)
    for row in test["waves"]:
        assert len(row) == n+1 and all(len(p) == 5 for p in row)
        assert all(sum(coords) == 0 for coords in zip(*row))
    return flatten([n, size, test["colours"], test["minor_products"], test["waves"]])


def run():
    dims = [dimension(n) for n in range(6, 13)]
    assert dims == [1, 1, 3, 16, 22, 12, 9]
    print("dimensions at arities 6 to 12", dims)
    source = Path(__file__).resolve()
    tests = json.loads(source.with_name("witnesses.json").read_text())
    assert [t["arity"] for t in tests] == [9, 10]
    data = " ".join(str(z) for test in tests for z in inputs(test))
    with TemporaryDirectory() as directory:
        binary = Path(directory) / "verify"
        subprocess.run(["g++", "-std=c++17", "-O3", source.with_suffix(".cpp"),
                        "-o", binary], check=True)
        output = subprocess.check_output([binary], input=data, text=True)
    ranks = []
    for test, row in zip(tests, output.splitlines(), strict=True):
        count, maximum, *values = map(int, row.split())
        assert values == list(flatten(test["values"]))
        size = len(test["waves"])
        m = Matrix(size, size, values)
        det = m.det()
        assert det != 0 and str(det) == test["determinant"]
        print("arity", test["arity"], "assignments", count, "maximum original minor",
              maximum, "determinant", det)
        ranks.append(size)
    assert sum(ranks) == dims[4]
    print("ranks", ranks, "degree-ten cohomology zero")


if __name__ == "__main__":
    run()
