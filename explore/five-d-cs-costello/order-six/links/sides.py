"""Completed prism and K33 scalar moments for the two-link cut."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from operator import itemgetter
from pathlib import Path
import json
import sys

from flint import fmpq

import local

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "circuit-general" / "cores"))
import gutil
import odd_three_point


@cache
def maps(shape):
    return tuple(itemgetter(*m) for m in local.closure(shape)[1])


@cache
def orbit(shape, row):
    return min(f(row) for f in maps(shape))


@cache
def period(name, row):
    values = odd_three_point.integrate(name, row, Q(sum(row), 4))
    return tuple(fmpq(a.numerator, a.denominator) for a in values)


def vectors(mark):
    B, F, V, W, L, Qb = local.forms(mark)
    lifted = local.homogeneous(B ** (3 - local.lpower(mark)) * L)
    r0, r1, r2, k = local.completed(mark)
    return (*lifted, r0, r1, r2, Qb, k)


def close(index):
    return 5 - int(index >= 6) - int(index == 10)


def row(mark, k, index):
    return tuple(1 + int(k[j]) + mark[1:].count(j) for j in range(8)) + (close(index),)


@cache
def checks(shape):
    edges = local.EDGES[shape] + ((0, 1),)
    masks = [
        (itemgetter(*(i for i in range(9) if mask >> i & 1)), h)
        for mask, h in gutil.subset_ranks(edges)
        if h
    ]
    return masks


@cache
def margin(shape, powers):
    assert sum(powers) == 22
    return min(2 * sum(pick(powers)) - 11 * h for pick, h in checks(shape))


def validate(mark, slots):
    """Test all base monomials with the tail variables still independent."""
    shape = mark[0]
    _, F, V, W, _, _ = local.forms(mark)
    support = {w[:8] for w in F.monoms()}
    assert {w[:8] for p in (V, W) for w in p.monoms()} <= support
    edges = local.EDGES[shape] + ((0, 1),)
    assert support == {tuple(int(i in c) for i in range(8)) for c in gutil.cotrees(edges) if 8 not in c}
    powers = {row(mark, k, index) for index, poly in enumerate(slots) for k in poly.monoms()}
    best = min(margin(shape, w) for w in powers)
    assert best > 0
    return len(powers), best


def integral(mark):
    shape = mark[0]
    name = local.closure(shape)[0]
    _, _, V, W, _, _ = local.forms(mark)
    slots = vectors(mark)
    count, best = validate(mark, slots)
    moments = []
    for index, value in enumerate(slots):
        for p in range(3):
            for q in range(3 - p):
                poly = value * V**p * W**q
                if mark[1] == mark[2]:
                    # The second downstream fraction is r times a free unit variable.
                    poly = local.CTX.from_dict(
                        {(*k[:8], k[8] + k[9] + 1, *k[9:]): c for k, c in poly.terms()}
                    )
                den = 1
                for t in (8, 9):
                    factor, poly = poly.integral(t)
                    den *= int(factor)
                    poly = poly.subs({t: 1})
                settings = Counter()
                for k, c in poly.terms():
                    powers = row(mark, k, index)
                    assert sum(powers) == 22 + 4 * (p + q)
                    settings[orbit(shape, powers)] += int(c)
                values = [fmpq(0)] * 2
                for powers, c in settings.items():
                    a, b = period(name, powers)
                    values[0] += a * c
                    values[1] += b * c
                moments.append([index, p, q, *[str(x / den) for x in values]])
    assert len(moments) == 66
    return dict(base_powers=count, twice_min_margin=best, moments=moments)


def calculate():
    tags = sorted(json.loads((HERE / "local.json").read_text())["forms"])
    assert len(tags) == 19
    data = {}
    for key in tags:
        data[key] = integral((key[0], int(key[1]), int(key[2])))
        print(
            key,
            data[key]["base_powers"],
            data[key]["twice_min_margin"],
            period.cache_info().currsize,
            flush=True,
        )
    return dict(
        profiles=data, periods=period.cache_info().currsize, base_settings=margin.cache_info().currsize
    )


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    dest = HERE / "sides.json"
    text = json.dumps(calculate(), sort_keys=True, indent=1) + "\n"
    if args.write:
        dest.write_text(text)
    else:
        assert dest.read_text() == text
