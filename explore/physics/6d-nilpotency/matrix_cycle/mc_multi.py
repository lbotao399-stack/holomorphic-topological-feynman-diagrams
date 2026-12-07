"""Matrix-cycle (Q^2)_{hbar^5} mod p: one colour enumeration per (pattern, input order), many momentum points.
Momenta enter histories as formal labels and are substituted afterwards.
Usage: python mc_multi.py SEED BUDGET OUT.jsonl --pattern P --types t1,...,t6 --points M"""
import json, random, time
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import product

from colours import histories, trees, Integral
from mc_general import composition_value, P, modq


class Lin:
    __slots__ = ("d", "h")

    def __init__(self, d):
        self.d = tuple(sorted((k, v) for k, v in d.items() if v))
        self.h = hash(self.d)

    def __add__(self, o):
        if isinstance(o, int) and o == 0:
            return self
        c = Counter(dict(self.d))
        c.update(dict(o.d))
        return Lin(c)

    __radd__ = __add__

    def __eq__(self, o):
        return isinstance(o, Lin) and self.d == o.d

    def __hash__(self):
        return self.h

    def value(self, point):
        return sum(c * point[j][a] for (j, a), c in self.d)


def formal(n):
    return tuple(tuple(Lin({(j, a): 1}) for a in range(3)) for j in range(n + 3))


def subst(vecs, point):
    return tuple(None if s is None else tuple(x.value(point) for x in s) for s in vecs)


def main():
    ap = ArgumentParser()
    ap.add_argument("seed", type=int)
    ap.add_argument("budget", type=float)
    ap.add_argument("out")
    ap.add_argument("--pattern", required=True)
    ap.add_argument("--types", required=True)
    ap.add_argument("--points", type=int, default=10)
    a = ap.parse_args()
    n = 5
    types = tuple(a.types.split(","))
    t0 = time.time()
    symbolic = {}
    for k in range(n + 1):
        for outer, inner in product(trees(k), trees(n - k)):
            terms, count = histories(inner, outer, a.pattern, types, formal(n))
            symbolic[(outer, inner)] = (terms, count)
    tcol = time.time() - t0
    print("pattern", a.pattern, "types", a.types, "colour enumeration %.0fs" % tcol,
          "compositions with histories", sum(1 for t, c in symbolic.values() if c), flush=True)
    rng = random.Random(a.seed)
    p = P()
    last = 0
    for m in range(a.points):
        if time.time() - t0 + 1.3 * last > a.budget:
            break
        t1 = time.time()
        point = tuple(tuple(rng.randint(-9, 9) for _ in range(3)) for _ in range(n + 3))
        rows = {}
        for (outer, inner), (terms, count) in symbolic.items():
            num = Counter()
            for key, c in terms.items():
                nk = Integral(subst(key.inner_sources, point), subst(key.outer_sources, point), key.spoke)
                num[nk] += c
            num = {k: c for k, c in num.items() if c}
            val = composition_value(outer, inner, num) if num else 0
            rows[outer.name + "|" + inner.name] = (count, val * modq(outer.kappa * inner.kappa) % p)
        tot = sum(v for _, v in rows.values()) % p
        nz = {s: v for s, (_, v) in rows.items() if v}
        nb = sum(a.pattern[i] != a.pattern[(i + 1) % 14] for i in range(14))
        rec = dict(seed=a.seed, index=m, pattern=a.pattern, boundaries=nb, types=types, momenta=point, P=p,
                   residual=tot, nonzero=nz, with_histories=sum(1 for c, _ in rows.values() if c),
                   seconds=round(time.time() - t1, 1))
        with open(a.out, "a") as fh:
            fh.write(json.dumps(rec) + "\n")
        last = time.time() - t1
        print(m, "nonzero", len(nz), "residual", tot, "%.0fs" % last, flush=True)
        assert tot == 0
    print("done, %.0fs" % (time.time() - t0))


if __name__ == "__main__":
    main()
