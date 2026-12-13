"""Check the scalar powers and exact periods from high-four/lifts/collapse.py."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import permutations
from math import prod, factorial, comb
from operator import itemgetter
from pathlib import Path
import gzip
import json
import sys

from flint import fmpq
import numpy as np

CIRCUIT = Path(__file__).resolve().parents[2] / "explore/circuit-general"
LIFTS = CIRCUIT / "high-four/lifts"
sys.path[:0] = [str(CIRCUIT / "assembly"), str(CIRCUIT / "high-four/census")]
from enumerate_four import skeletons
import periods


def require(condition, reason):
    if not condition:
        raise ArithmeticError(reason)


def bridgeless(edges):
    """Rows encode power sum on the subset minus q times its cycle rank."""

    def cycles(mask):
        components = list(range(6))
        count = 0
        for i, (u, v) in enumerate(edges):
            if (mask >> i) & 1:
                a, b = components[u], components[v]
                count += int(a == b)
                components = [a if x == b else x for x in components]
        return count

    constraints = []
    for mask in range(1, (1 << len(edges)) - 1):
        r = cycles(mask)
        bits = [int(mask >> i & 1) for i in range(len(edges))]
        if all(cycles(mask ^ (1 << i)) < r for i, x in enumerate(bits) if x):
            constraints.append(bits + [-r])
    return np.array(constraints, dtype=np.int16)


def period_function(edges, name):
    """Find *all* vertex bijections to a tabulated family, independently."""
    matches = []
    if name in ("prism", "K33"):
        idx = {frozenset(e): i for i, e in enumerate(edges)}
        for p in permutations(range(6)):
            try:
                slots = [idx[frozenset((p[u], p[v]))] for u, v in periods.FAMILIES[name]]
            except KeyError:
                continue
            matches.append(itemgetter(*slots))
        require(len(matches) == {"K33": 72, "prism": 12}[name], "family isomorphisms")
        for q in (8, 9):
            require(
                (CIRCUIT / f"assembly/tables/{name}_q{q}.json").is_file(), "missing period table"
            )

    powers = []

    @cache
    def scalar(q, p):
        require(
            len(p) == len(edges) and sum(p) == 4 * q and all(0 < x < q for x in p), "power range"
        )
        powers.append((*p, q))
        if matches:
            values = periods.table(name, q)[min(iso(p) for iso in matches)]
        else:
            values = periods.period(edges, p, q)
        require(set(values) <= {"1", "z3", "z5"}, "period basis")
        divisor = prod(factorial(x - 1) for x in p)
        vals = [Q(values.get(key, 0)) / divisor for key in ("1", "z3", "z5")]
        return [(j, fmpq(x.numerator, x.denominator)) for j, x in enumerate(vals) if x]

    return scalar, powers, len(matches)


def replay(directory, archived):
    sources = defaultdict(dict)
    for line in gzip.open(LIFTS / "frames.jsonl.gz"):
        d, i, sk, lengths, seed, *_ = json.loads(line)
        require((d, i) not in sources[sk], "duplicate frame")
        sources[sk][d, i] = (lengths, seed)

    report = []
    for k, (_, pairs, mult, _, name) in enumerate(skeletons()):
        edges = tuple(e for e, n in zip(pairs, mult) for _ in range(n))
        scalar, powers, matches = period_function(edges, name)
        files = sorted((directory / "reduced").glob(f"{k}-*.json.gz"))
        nrows = nterms = 0
        for filename in files:
            with gzip.open(filename) as stream:
                sk, base, seed, _, _, targets = json.load(stream)
            require(sk == k and targets, "parent skeleton")
            for d, i, terms in targets:
                require(d in (4, 5) and sources[k].pop((d, i)) == (base, seed), "frame identity")
                computed = [fmpq(0) for _ in range(3)]
                for p, c in terms:
                    for j, y in scalar(d + 4, tuple(p)):
                        computed[j] += c * y
                require(archived[d, i] == tuple(computed), f"triple {(d,i)}")
                nrows += 1
                nterms += len(terms)
        require(not sources[k] and powers, "missing data")
        inequalities = bridgeless(edges)
        arr = np.array(powers, dtype=np.int16)
        slack = int((arr @ inequalities.T).min())
        require(slack > 0, "primitive inequalities")
        entry = dict(
            skeleton=k,
            core=name,
            bijections=matches,
            parents=len(files),
            rows=nrows,
            terms=nterms,
            distinct_powers=len(powers),
            subsets=len(inequalities),
            min_slack=slack,
        )
        report.append(entry)
        print(entry, flush=True)
        scalar.cache_clear()
        for q in (8, 9):
            periods.system(q).class_cache.clear()

    totals = {
        key: sum(r[key] for r in report) for key in ("parents", "rows", "terms", "distinct_powers")
    }
    require(list(totals.values()) == [238, len(archived), 2075901, 554237], "totals")
    totals["inequalities"] = sum(r["distinct_powers"] * r["subsets"] for r in report)
    return report, totals


def zeta_bounds(s, n=64, r=13):
    """Euler-Maclaurin with an absolute bound on the periodic Bernoulli integral."""
    B = [Q(1)]
    for m in range(1, 2 * r + 1):
        B.append(-sum(comb(m + 1, j) * b for j, b in enumerate(B)) / (m + 1))
    v = sum(Q(1, i**s) for i in range(1, n)) + Q(1, (s - 1) * n ** (s - 1)) + Q(1, 2 * n**s)
    for k in range(1, r + 1):
        term = B[2 * k] * prod(range(s, s + 2 * k - 1)) / (factorial(2 * k) * n ** (s + 2 * k - 1))
        v += term
    return v - abs(term), v + abs(term)


def separation(archived):
    bound3, bound5 = map(zeta_bounds, (3, 5))
    signs = {4: Counter(), 5: Counter()}
    intervals = {}
    for (d, i), triple in archived.items():
        a, b, c = (Q(int(x.numerator), int(x.denominator)) for x in triple)
        if not any(triple):
            signs[d]["zero"] += 1
            continue
        values = [a + b * y + c * z for y in bound3 for z in bound5]
        require(max(values) < 0 or min(values) > 0, "sign unresolved")
        sign = 1 if min(values) > 0 else -1
        signs[d]["positive" if sign == 1 else "negative"] += 1
        key = (sign * a, sign * b, sign * c)
        positive = [abs(x) for x in values]
        intervals[key] = (min(positive), max(positive))
    ordered = sorted(intervals.values())
    separation = min(v[0] - u[1] for u, v in zip(ordered, ordered[1:]))
    require(len(ordered) == 11663 and separation > Q(1, 10**21), "separation")
    return dict(
        signs=signs,
        nonzero_absolute_values=len(ordered),
        gap_strictly_greater_than="1/10^21",
        first_omitted_index=64,
        bernoulli_corrections=13,
    )


def run(directory):
    raw = gzip.decompress((LIFTS / "values.jsonl.gz").read_bytes())
    archive = {}
    for line in raw.splitlines():
        d, i, a, b, c = json.loads(line)
        require((d, i) not in archive, "duplicate archived row")
        archive[d, i] = tuple(map(fmpq, (a, b, c)))
    require(len(archive) == 12403, "archive length")
    rows, counts = replay(directory, archive)
    return dict(
        values_sha256=sha256(raw).hexdigest(),
        totals=counts,
        intervals=separation(archive),
        skeletons=rows,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "directory", type=Path, help="Directory containing reduced/ from collapse.py"
    )
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = Path(__file__).with_suffix(".json")
    data = json.dumps(run(args.directory), indent=2) + "\n"
    if args.write:
        receipt.write_text(data)
    else:
        require(data == receipt.read_text(), "primitive receipt changed")
