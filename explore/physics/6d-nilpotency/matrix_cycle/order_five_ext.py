"""Matrix-cycle (Q^2)_{hbar^5} on all 30 orderings of g1,g2,b,b,b,b and random rational momenta.

Exact rationals.  Usage:
  python order_five_ext.py points --first 0 --last 30 --npts 3 --seed S --out file.jsonl
  python order_five_ext.py interp --first 0 --last 30 --free k --seed S --out file.jsonl
"""
from argparse import ArgumentParser
from fractions import Fraction
from itertools import permutations, product
import json, time
from random import Random

from colours import histories, trees
from order_five import bare, indices, newton, momenta as base_momenta
from path_integral import ONE, path_integral


def graph_sum(n, types, momenta):
    pattern = "d" * (n + 1) + "s" * (n + 3)
    rows = {}
    for a in range(n + 1):
        for outer, inner in product(trees(a), trees(n - a)):
            terms, count = histories(inner, outer, pattern, types, momenta)
            value = Fraction(0)
            for key, coefficient in terms.items():
                insertion = bare(inner, key.inner_sources) if inner.order else ONE
                if outer.order:
                    scalar = (bare(outer, key.outer_sources) if not inner.order
                              else path_integral(outer, key.outer_sources, key.spoke, insertion))
                else:
                    scalar = insertion
                assert not scalar or not any(scalar.degrees())
                value += coefficient * Fraction(str(scalar))
            rows[outer.name + "|" + inner.name] = (count, outer.kappa * inner.kappa * value)
    return rows


def orderings():
    return sorted(set(permutations(("g1", "g2", "b", "b", "b", "b"))))


def rat(rng, H=9):
    return Fraction(rng.randint(-H, H), rng.randint(1, H))


def main():
    p = ArgumentParser()
    p.add_argument("mode", choices=["points", "interp"])
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--last", type=int, default=30)
    p.add_argument("--npts", type=int, default=3)
    p.add_argument("--free", type=int, default=7)
    p.add_argument("--seed", type=int, default=1)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    n = 5
    words = orderings()
    assert len(words) == 30
    fh = open(a.out, "a")
    for w in range(a.first, a.last):
        types = words[w]
        t0 = time.time()
        if a.mode == "points":
            rng = Random(1000 * a.seed + w)
            for k in range(a.npts):
                mom = tuple(tuple(rat(rng) for _ in range(3)) for _ in range(n + 3))
                rows = graph_sum(n, types, mom)
                total = sum(v for _, v in rows.values())
                nz = {s: str(v) for s, (_, v) in rows.items() if v}
                rec = dict(word=w, types=types, point=k, seed=a.seed, momenta=[[str(x) for x in m] for m in mom],
                           residual=str(total), nonzero=nz, compositions=len(rows),
                           histories=sum(c for c, _ in rows.values()))
                fh.write(json.dumps(rec) + "\n"); fh.flush()
                print(w, "".join(t[0:2] for t in types), k, "residual", total, "nonzero", len(nz),
                      "%.1fs" % (time.time() - t0), flush=True)
                assert total == 0
        else:
            free = a.free if a.free >= 0 else w % 8
            rng = Random(7000 * a.seed + 31 * w + free)
            base = [tuple(rat(rng) for _ in range(3)) for _ in range(n + 3)]
            names, coefficients, nodes = None, {}, indices(n)
            for kk in nodes:
                mom = list(base)
                mom[free] = kk
                rows = graph_sum(n, types, tuple(mom))
                assert sum(v for _, v in rows.values()) == 0
                if names is None:
                    names = sorted(rows)
                    coefficients = {s: {} for s in names}
                for s in names:
                    c = rows[s][1] - newton(coefficients[s], kk)
                    if c:
                        coefficients[s][kk] = c
                assert sum(coefficients[s].get(kk, 0) for s in names) == 0
            extra = tuple(rat(rng) for _ in range(3))
            mom = list(base); mom[free] = extra
            rows = graph_sum(n, types, tuple(mom))
            for s in names:
                assert newton(coefficients[s], extra) == rows[s][1], (w, s)
            ncoef = sum(len(c) for c in coefficients.values())
            nzc = sorted(s for s in names if coefficients[s])
            rec = dict(word=w, types=types, free=free, seed=a.seed, base=[[str(x) for x in m] for m in base],
                       nodes=len(nodes), nonzero_compositions=nzc, nonzero_newton_coefficients=ncoef,
                       coefficient_sums_zero=True, extra_point=[str(x) for x in extra])
            fh.write(json.dumps(rec) + "\n"); fh.flush()
            print(w, "".join(t[0:2] for t in types), "free", free, "56 nodes: all coefficient sums 0;",
                  "nonzero compositions", len(nzc), "nonzero coeffs", ncoef, "%.1fs" % (time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
