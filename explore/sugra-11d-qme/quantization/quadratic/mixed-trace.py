"""Generate homogeneous gauge covariants and all support profiles through -3."""

from math import comb, isqrt
import sys
from pathlib import Path
from runpy import run_path

from flint import fmpq, nmod_poly

kg = run_path(str(Path(__file__).with_name("singular-transition.py")))["KG"]
three = sys.argv[1:] == ["--three"]
prime = 251 if three else 1000003
assert all(prime % i for i in range(2, isqrt(prime) + 1))


def inv(x):
    return pow(x, -1, prime)


# On a=0, b=1, I=1. X is the remaining cubic coefficient c.
X = nmod_poly([0, 1], prime)
J = 3 * X - X**3
d = (X**2 - 1) * inv(3)


def covariants(n):
    rows = kg(n)
    size = (n + 1) // 2
    assert len(rows) == size
    print(n, size)
    for degree, row in rows:
        for h in range(size):
            f = X * 0
            for (i, j, k), x in row.items():
                assert i + 3 * j + 2 * k == degree
                if i < h:
                    continue
                x = fmpq(x)
                coeff = int(x.p) * inv(int(x.q)) * comb(n - h, i - h)
                coeff *= pow(-inv(3), i - h + k, prime) * pow(inv(27), j, prime)
                f += J**j * X ** (i - h) * d**h * (coeff % prime)
            assert len(f) <= degree + h + 1
            print(len(f), *f)


def profiles(excess, smallest=1):
    if excess == 0:
        yield ()
        return
    for i in range(smallest, excess + 1):
        for tail in profiles(excess - i, i):
            yield (i + 3,) + tail


assert sys.argv[1:] in ([], ["--pairs"], ["--three"])
pairs = len(sys.argv) == 2
print(prime)
for n in range(4, 27 if three else 29):
    covariants(n)
for u in (1, 2):
    for r in range(1, 16):
        for s in range(1, 30):
            excess = 31 - 2 * r - s - 3 * u
            for profile in profiles(excess):
                k = len(profile)
                level = 17 + 2 * (k - r - s - u)
                if level >= 3 and (
                    k == 3 if three else (k <= 2 if pairs else level <= 11)
                ):
                    assert 1 <= k <= 25 and max(profile) <= 28
                    print(k, *profile, r, s, u, level)
