"""Initial restrictions, orthogonal kernel, formal cyclic tests and the lower projection."""

import os
import sys
from collections import Counter
from importlib.util import module_from_spec, spec_from_file_location
from itertools import combinations
from math import comb, factorial
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path.insert(0, str(wall / "old18"))
import counts as previous

from shear8 import one, partitions

spec = spec_from_file_location("cyclic19", wall / "cyclic19" / "check.py")
cyclic = module_from_spec(spec)
spec.loader.exec_module(cyclic)
k = previous.k


def sizes():
    direct = {x.split()[0] for x in (here / "direct.txt").read_text().splitlines()}
    types = [
        s
        for s in partitions(19)
        if one(s) and not previous.transport.keep(s) and k.label(s) not in direct
    ]
    assert len(types) == 11
    K = previous.transport.colour19()
    P = k.char(k.coefficients, 19)
    odd = k.char(lambda p: k.extra((11, 3, 3), p), 19)
    for shape in k.odd - {(11, 3, 3)}:
        d = k.char(lambda p, shape=shape: k.extra(shape, p), 19)
        assert not set(types).intersection(d)
    initial = k.char(lambda p: previous.first(p) + k.extra((15, 3), p), 19)
    first = Counter(
        line.split()[0] for line in (here / "first.txt").read_text().splitlines()
    )
    assert first == Counter({k.label(s): initial[s] for s in types if initial[s]})
    expected = {}
    for s in types:
        name = k.label(s)
        top = K[s] - P[s] - odd[s]
        assert top >= 0 and 0 <= odd[s] <= 1
        if top:
            expected["top", name] = top
        if odd[s]:
            expected["odd", name] = 2
        print(
            name, "first", initial[s], "K", K[s], "P", P[s], "odd", odd[s], "top", top
        )
    for line in (here / "spin.txt").read_text().splitlines():
        tag, name, m, *columns = line.split()
        assert expected.pop((tag, name)) == int(m) == len(columns)
    assert not expected
    cyclic.targets = types
    expected = {(m, name): count for m, name, count in cyclic.expected()}
    print("cyclic types", len(expected), "copies", sum(expected.values()))
    for line in (here / "columns.txt").read_text().splitlines():
        m, name, count, *columns = line.split()
        assert expected.pop((int(m), name)) == int(count) == len(columns)
    assert not expected


def transvectant(word, metric):
    # The selected second labels occur twice in each raw trace.
    assert len(word) == 12 and len(metric) == 2 and (word + metric).count("X") == 7
    a = [0] * 5
    for i, j in combinations(range(12), 2):
        left = j - i - 1
        right = 10 - left
        a[(word[i] + word[j] + metric).count("X")] += comb(10, 2) - 3 * left * right
    z = sum(
        v
        * (-1) ** i
        * comb(4, i)
        * factorial(i)
        * factorial(4 - i)
        * factorial(7 - i)
        * factorial(3 + i)
        // 36
        for i, v in enumerate(a)
    )
    print(word, metric, a, z)
    return z


def lower():
    assert not k.char(lambda p: k.cyclic(12, p), 14)[10, 4]
    assert not k.char(lambda p: k.cyclic(10, p), 12)[6, 6]
    d = k.char(
        lambda p: sum(k.cyclic(10, x) * k.cyclic(2, y) for x, y in k.split(p)), 14
    )
    assert d[10, 4] == 1
    z = -180 * 8 * 84 * 6 * (
        transvectant("X" * 7 + "Y" * 5, "YY") + transvectant("X" * 5 + "Y" * 7, "XX")
    ) - 20160**2 // (2 * 6 * 4) * transvectant("XY" * 6, "XY")
    assert z == -48283361280000
    print("lower C10 C2", z, z % 1009)


if __name__ == "__main__":
    assert __debug__
    sizes()
    lower()
