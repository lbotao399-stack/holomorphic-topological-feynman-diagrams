"""Certify inserted share dimensions by a direct sum of polynomial cones."""

from collections import Counter
from hashlib import sha256
from itertools import product
from math import gcd, comb
from pathlib import Path
import gzip
import json

BASE = (
    Path(__file__).resolve().parents[2]
    / "explore/circuit-general/bulk3-angular/share-hilbert"
)
# Homogeneous exponent order w,s3,s2,s1,s0, smallest first.
MON = sorted((11 - sum(t), *t) for t in product(range(5), repeat=4) if sum(t) <= 11)
SCALE = [64**j for j in range(4, -1, -1)]


def key(t):
    return sum(v * p for v, p in zip(t, SCALE))


def powers(n):
    return tuple(n // p % 64 for p in SCALE)


def primitive(f):
    g = gcd(*f.values())
    if f[min(f)] < 0:
        g = -g
    return {i: v // g for i, v in f.items()}


def cancel(f, g, shift):
    m = min(f)
    a, b = f[m], g[m - shift]
    d = gcd(a, b)
    if b != d:
        f = {i: v * (b // d) for i, v in f.items()}
    for i, v in g.items():
        j = i + shift
        t = f.get(j, 0) - (a // d) * v
        if t:
            f[j] = t
        else:
            f.pop(j, None)
    return f


def degree_twelve(rows):
    piv = {}
    for h in rows:
        for v in SCALE:
            f = {i + v: c for i, c in h.items()}
            while f and min(f) in piv:
                f = cancel(f, piv[min(f)], 0)
            if f:
                piv[min(f)] = primitive(f)
    return piv


def disjoint(gens):
    # At a leaf every suffix exponent is free. Above it, individual
    # branches below the cap are frozen and the cap itself is free.
    cones = []

    def visit(prefix, free, candidates):
        d = len(prefix)
        for exp, m in candidates:
            if not any(exp[d:]):
                t = prefix + (0,) * (5 - d)
                cones.append((t, free + tuple(range(d, 5)), m))
                return len(cones) - 1
        cap = max(exp[d] for exp, m in candidates)
        return tuple(
            (
                visit(
                    prefix + (j,),
                    free + ((d,) if j == cap else ()),
                    [(e, m) for e, m in candidates if e[d] <= j],
                )
                if any(e[d] <= j for e, m in candidates)
                else None
            )
            for j in range(cap + 1)
        )

    tree = visit((), (), [(powers(m), m) for m in gens])

    def locate(n):
        t = tree
        for u in SCALE:
            if type(t) is not tuple:
                break
            t = t[min(n // u % 64, len(t) - 1)]
        return t

    return cones, locate


def check(rows):
    basis = [{key(MON[i]): v for i, v in r} for r in rows]
    gens = {min(f): f for f in basis}
    assert len(gens) == len(rows)
    piv = degree_twelve(basis)
    predicted = {x + i for x in gens for i in SCALE}
    assert predicted <= piv.keys()
    extra = sorted(piv.keys() - predicted)
    for m in extra:
        gens[m] = piv[m]
    cones, locate = disjoint(gens)
    for i, (a, free, m) in enumerate(cones):
        assert all(u >= v for u, v in zip(a, powers(m))) and locate(key(a)) == i
        assert sum(a) < 60
    assert all(key(cones[locate(m)][0]) == m for m in gens)
    histogram = Counter()
    growth = Counter()
    borders = 0
    steps = 0
    for i, (a, free, m) in enumerate(cones):
        histogram[sum(a) - 11, len(free)] += 1
        for j in range(5):
            if j in free:
                continue
            borders += 1
            t = key(a) + SCALE[j]
            r = locate(t)
            assert r is not None and cones[r][0] > a
            if cones[r][2] == m:
                continue
            f = {t - m + l: b for l, b in gens[m].items()}
            while f:
                v = min(f)
                pos = locate(v)
                assert pos is not None
                base = cones[pos][2]
                f = cancel(f, gens[base], v - base)
                steps += 1
    for (d, n), c in histogram.items():
        for j in range(6 - n):
            growth[d + j] += c * (-1) ** j * comb(5 - n, j)
    num = [growth[j] for j in range(1 + max(i for i, v in growth.items() if v))]
    assert num[0] == len(rows) and 5 * num[0] + (num[1] if len(num) > 1 else 0) == len(
        piv
    )
    return dict(
        affine=len(piv),
        extra=len(extra),
        cones=len(cones),
        borders=borders,
        steps=steps,
        leading=sorted({f[min(f)] for f in gens.values()}),
        numerator=num,
        blocks=sorted((d, n, c) for (d, n), c in histogram.items()),
    )


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = json.loads((BASE / "checks.json").read_text())
    results = []
    with gzip.open(BASE / "bases.jsonl.gz", "rb") as file:
        for i, line in enumerate(file):
            ref = data["records"][i]
            assert (
                ref["index"] == i
                and sha256(line.strip()).hexdigest() == ref["rows_sha256"]
            )
            d = check(json.loads(line))
            assert d["numerator"] == ref["num"]
            results.append(d)
    assert len(results) == 410
    out = {
        k: sum(d[k] for d in results)
        for k in ("affine", "extra", "cones", "borders", "steps")
    }
    out["leading"] = sorted(set(a for d in results for a in d["leading"]))
    out["digest"] = sha256(json.dumps(results, sort_keys=True).encode()).hexdigest()
    out["numerator"] = [
        sum(d["numerator"][j] for d in results if j < len(d["numerator"]))
        for j in range(max(len(d["numerator"]) for d in results))
    ]
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
