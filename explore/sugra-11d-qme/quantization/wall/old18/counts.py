"""Multiplicity bounds before and after the first Cartan tests."""

import os
import sys
from fractions import Fraction
from functools import cache
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(os.environ.get("WALL_ROOT", here.parent))
sys.path.insert(0, str(wall / "h1"))
import check as h1
import transport

k = h1.k
groups = ((), (8,), (12,), (14,), (6, 6), (10, 4), (8, 8), (8, 4, 4), (18,))


@cache
def start(s, p):
    return sum(h1.metrics(a) * h1.start(s, b) for a, b in k.split(p))


@cache
def bracket(s, p):
    if sum(p) != sum(s) + 1 or not s:
        return 0
    if s == (8, 8):
        return sum(bracket((8,), a) * h1.start((8,), b) for a, b in k.split(p))
    return k.extra(s, p)


def first(p):
    if sum(p) == 18:
        return sum(start(s, p) for s in groups)
    return sum(
        h1.metrics(a) * bracket(s, b) + bracket((2,), a) * start(s, b)
        for a, b in k.split(p)
        for s in groups
    )


def previous_metric(t):
    assert sum(t) <= 4
    if not t:
        return Fraction(1)
    if sum(t) <= 3:
        return k.cyclic(2, t)
    return k.cyclic(2, t) + h1.metrics(t)


def main():
    lengths = {
        18: [(11, 5, 2), (9, 6, 3)],
        19: [(13, 5, 1), (11, 7, 1), (12, 6, 1), (10, 6, 3)],
    }
    name, raw, marked, *cols = (here / "e41.txt").read_text().split()
    assert name == "e41" and int(raw) + int(marked) == len(cols) == 940
    K = transport.colour19()
    initial = {}
    records = {}
    for n, shapes in lengths.items():
        ker = K if n == 19 else k.char(k.model, n)
        p = k.char(k.coefficients, n)
        odd = k.char(lambda t: sum(k.extra(s, t) for s in k.odd), n)
        tetra = k.char(lambda t: k.extra((8, 4, 4), t), n)
        full555 = k.char(
            lambda t: sum(
                previous_metric(a) * k.extra((5, 5, 5), b)
                for a, b in k.split(t)
                if sum(b) >= 15
            ),
            n,
        )
        assert not any(full555[s] for s in shapes)
        upper = k.char(first, n)
        three = k.char(lambda t: k.extra((15, 3), t), n)
        for s in shapes:
            name = k.label(s)
            first_rank = ker[s] - p[s] - odd[s]
            assert first_rank >= 0
            assert not three[s]
            initial[name] = upper[s]
            if first_rank:
                records["top", name] = (ker[s], 0, first_rank)
            if odd[s] or tetra[s]:
                records["joint", name] = (ker[s], tetra[s], ker[s] + tetra[s])
            print(
                name,
                "first",
                upper[s],
                "K",
                ker[s],
                "P",
                p[s],
                "odd",
                odd[s],
                "top",
                first_rank,
                "tetra",
                tetra[s],
            )
    for row in (here / "first.txt").read_text().splitlines():
        initial[row.split()[0]] -= 1
    assert all(x == 0 for x in initial.values())
    for row in (here / "spin.txt").read_text().splitlines():
        mode, name, a, b, m, *cols = row.split()
        assert (int(a), int(b), int(m)) == records.pop((mode, name))
        assert len(cols) == int(m)
    assert not records


if __name__ == "__main__":
    main()
