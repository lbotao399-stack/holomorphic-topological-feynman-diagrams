"""Bare four-loop integrals. Each row is an exact triple in 1, zeta(3), zeta(5)."""

from collections import Counter
from fractions import Fraction
from functools import cache
from hashlib import sha256
from math import factorial, prod
from operator import itemgetter
from pathlib import Path
import gzip
import json
import sys

from flint import fmpq

from chart import HERE, require, skeletons
from collapse import cases
from minor import path_of

sys.path.insert(0, str(HERE.parents[1] / "assembly"))
import periods


def normalized(value, p):
    require(set(value) <= {"1", "z3", "z5"}, "Period basis")
    divisor = prod(factorial(x - 1) for x in p)
    return tuple(
        fmpq(v.numerator, v.denominator * divisor)
        for v in (value.get(k, 0) for k in ("1", "z3", "z5"))
    )


def evaluator(sk, q):
    vs, pairs, mult, _, core = skeletons()[sk]
    edges = tuple(e for e, n in zip(pairs, mult) for _ in range(n))

    def direct(p):
        return normalized(periods.period(edges, p, q), p)

    if core not in periods.FAMILIES:
        return cache(direct)
    system = periods.system(q)
    f = list(periods.FAMILIES).index(core)
    perm = system.map_to_family(edges, list(range(9)), f)
    group = [itemgetter(*(perm[i] for i in a)) for a in system.fam[f]["autos"]]
    table = periods.table(core, q)

    @cache
    def value(p):
        pw = min(act(p) for act in group)
        return normalized(table[pw], pw)

    return value


def calculate(folder, sk, groups):
    get = {q: evaluator(sk, q) for q in (8, 9)}
    counts = Counter()
    rows = []
    for key, targets in sorted(groups.items()):
        if key[0] != sk:
            continue
        _, base, seed = key
        f = path_of(folder / "reduced", sk, base)
        i, b, s, n, _, data = json.load(gzip.open(f))
        require(
            (i, tuple(b), s) == key and [(d, j) for d, j, _ in data] == [t[:2] for t in targets],
            "Parent",
        )
        counts["parents"] += 1
        counts["parent_terms"] += n
        counts["expanded_terms"] += n * len(data)
        for d, index, terms in data:
            counts["scalar_terms"] += len(terms)
            c = [fmpq(0) for _ in range(3)]
            for p, a in terms:
                for j, x in enumerate(get[d + 4](tuple(p))):
                    c[j] += a * x
            rows.append([d, index, *map(str, c)])
    counts["distinct_scalar_requests"] = sum(v.cache_info().misses for v in get.values())
    return dict(counts), sorted(rows)


@cache
def zeta(s, m=160):
    denom = 1 - Fraction(1, 2 ** (s - 1))
    vals = [Fraction(1, i**s) for i in range(1, m + 1)]
    low = 0
    for j in range(1, m + 1):
        low += vals[0] / 2**j
        vals = [a - b for a, b in zip(vals, vals[1:])]
    return low / denom, (low + Fraction(1, 2**m)) / denom


def sign(a, b, c):
    if not any((a, b, c)):
        return 0
    lo = hi = a
    for w, x in ((3, b), (5, c)):
        y, z = zeta(w)
        lo += min(y * x, z * x)
        hi += max(y * x, z * x)
    require(lo > 0 or hi < 0, "Increase zeta precision")
    return 1 if lo > 0 else -1


def gather(folder, groups, write):
    counts = Counter()
    parents = Counter()
    coverage = {}
    sums = {}
    total = []
    for sk in range(17):
        stats, rows = json.load(open(folder / f"values-{sk}.json"))
        counts.update(stats)
        total += rows
        for d, i, a, b, c in rows:
            require((d, i) not in sums, "Unique index")
            sums[d, i] = tuple(map(Fraction, (a, b, c)))
    for (sk, base, seed), targets in groups.items():
        parents[sum(base) // 4] += 1
        for d, index, _, _ in targets:
            k = f"{d} from {sum(base)//4}"
            rec = coverage.setdefault(k, Counter())
            triple = sums[d, index]
            rec[("zero", "positive", "negative")[sign(*triple)]] += 1
            rec["z3"] += int(bool(triple[1]))
            rec["z5"] += int(bool(triple[2]))
    require(len(groups) == counts["parents"] == 238 and len(sums) == 12403, "Coverage")
    raw = "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in sorted(total)).encode()
    counts["distinct_nonzero_up_to_sign"] = len(
        {min(x, tuple(-v for v in x)) for x in sums.values() if any(x)}
    )
    report = dict(
        totals=dict(counts),
        parents=dict(parents),
        coverage=coverage,
        values_sha256=sha256(raw).hexdigest(),
        frames_sha256=sha256(gzip.decompress((HERE / "frames.jsonl.gz").read_bytes())).hexdigest(),
    )
    dest = HERE / "values.jsonl.gz"
    summary = HERE / "results.json"
    content = json.dumps(report, sort_keys=True, indent=2) + "\n"
    print(content)
    if write:
        dest.write_bytes(gzip.compress(raw, mtime=0))
        summary.write_text(content)
    else:
        require(
            content == summary.read_text() and raw == gzip.decompress(dest.read_bytes()),
            "Bare values",
        )


if __name__ == "__main__":
    folder = Path(sys.argv[1])
    groups = cases()
    for sk in range(17):
        if len(sys.argv) > 2 and sys.argv[2] != "--write" and int(sys.argv[2]) != sk:
            continue
        f = folder / f"values-{sk}.json"
        if f.exists():
            continue
        out = calculate(folder, sk, groups)
        print(sk, out[0], flush=True)
        temp = f.with_suffix(".part")
        temp.write_text(json.dumps(out))
        temp.replace(f)
        for q in (8, 9):
            periods.system(q).class_cache.clear()
    if len(sys.argv) == 2 or sys.argv[2] == "--write":
        gather(folder, groups, "--write" in sys.argv)
