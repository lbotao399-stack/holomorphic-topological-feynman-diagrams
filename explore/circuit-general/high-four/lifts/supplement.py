"""Recompute the second assignments from scratch, all with suffix moments."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import factorial, prod
from random import Random
import gzip
import json
import sys

from chart import HERE, point, require, skeletons, system
from frames import get_row
from tails import chain_indices, suffix
from integrate import evaluator, sign


@cache
def beta(a, b):
    # Consecutive suffix integrations, including all split volumes.
    power = a[-1] + b[-1]
    den = factorial(a[-1] - 1)
    for m, h in reversed(list(zip(a[:-1], b[:-1]))):
        den *= prod(range(power, power + m))
        power += m + h
    weight, rem = divmod(factorial(power - 1), den)
    require(not rem, "Integral factorial weight")
    return power, weight


def full(sk, d, rows):
    require(
        all(map(any, rows))
        and len(rows) + len(skeletons()[sk][0]) == 4 * d - 2
        and all(len(r) == d for r in rows)
        and all(sum(c) == 0 for c in zip(*rows)),
        "Source balance and support",
    )
    return [[0] * d for _ in skeletons()[sk][0]] + list(rows)


def cofactor(parent, child, owner, scale):
    # A separate incidence and cotree proof verifies constancy of the scale.
    rng = Random(89)
    for _ in range(12):
        t = [rng.randrange(1, 127) for e in owner]
        times = [sum(x for e, x in zip(owner, t) if e == i) for i in range(parent[0].N)]
        p = point(parent, times)
        if p:
            require(point(child, t) == p * scale, "Oriented lift")
            return
    raise ArithmeticError("No regular calibration")


def check():
    catalogue = json.loads(gzip.decompress((HERE.parent / "census/catalogue.json.gz").read_bytes()))
    table = {(D, i): row for D, i, *row in map(json.loads, gzip.open(HERE / "values.jsonl.gz"))}
    pending = {k for k, w in table.items() if w == ["0"] * 3}
    parents = defaultdict(list)
    stats = Counter()
    with (HERE / "supplement.jsonl").open() as stream:
        for D, i, sk, b, src, owner, scale, target, value in map(json.loads, stream):
            pending.remove((D, i))
            table[D, i] = value
            d = sum(b) // 4
            k, digits = catalogue[str(D)][i][:2]
            require(
                sk == k
                and len(owner) == 4 * D + 1
                and set(owner) == set(range(4 * d + 1))
                and abs(scale) == 3 ** (D - d),
                "Lift labels",
            )
            parent = get_row(sk, tuple(b))
            child = get_row(sk, tuple(map(int, digits)))
            cofactor(
                system(parent, full(sk, d, src)), system(child, full(sk, D, target)), owner, scale
            )
            key = (sk, tuple(b), tuple(map(tuple, src)))
            a = tuple(owner.count(j) for j in range(sum(b)))
            parents[key].append((D, i, a, scale, value))
            stats[f"{D} from {d}"] += 1
    require(not pending and len(parents) == 34, "Complete supplement")
    evaluations = cache(evaluator)
    for (sk, ls, src), rows in sorted(parents.items()):
        g = get_row(sk, ls)
        chains = chain_indices(g)
        p = suffix(g, full(sk, sum(ls) // 4, src))
        stats["parent_terms"] += len(p)
        # Group equal chain totals after exact integration in each fibre.
        monomials = [
            (tuple(tuple(int(b[j]) for j in ids) for ids in chains), int(c)) for b, c in p.terms()
        ]
        for D, i, a, scale, value in rows:
            splitting = [tuple(a[j] for j in ids) for ids in chains]
            total = Counter()
            for b, c in monomials:
                powers, mult = zip(*(beta(m, h) for m, h in zip(splitting, b)))
                total[powers] += c * prod(mult)
            result = [0] * 3
            for powers, k in total.items():
                if k:
                    stats["scalar_terms"] += 1
                    for j, v in enumerate(evaluations(sk, D + 4)(powers)):
                        result[j] += v * (scale * k)
            require(list(map(str, result)) == value and sign(*map(Fraction, value)), (D, i, value))
        del p, monomials
    for (D, i), row in table.items():
        s = sign(*map(Fraction, row))
        require(s != 0, "Incomplete support")
        stats[f"{D} positive" if s > 0 else f"{D} negative"] += 1
    stats["parents"] = len(parents)
    return stats


if __name__ == "__main__":
    report = json.dumps(check(), sort_keys=True, indent=2) + "\n"
    print(report)
    dest = HERE / "coverage.json"
    if sys.argv[1:] == ["--write"]:
        dest.write_text(report)
    else:
        require(dest.read_text() == report, "Coverage")
