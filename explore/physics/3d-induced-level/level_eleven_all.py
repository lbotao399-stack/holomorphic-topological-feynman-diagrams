"""Exact specialization certificate for every real, nonzero unequal-square pair at spin eleven."""

from collections import defaultdict
from heapq import heappop, heappush
import json
from pathlib import Path

from flint import fmpq_poly
from derivatives import ZERO, ONE, accumulate, q0, q2, lin
from level_eight import quotient
from level_eleven import inputs, prime, fourth, rank


def solve(cols):
    excluded = set()

    def remember(p):
        if p.degree() > 0:
            excluded.add(tuple(p / p.leading_coefficient()))

    def normalize(v):
        if not v:
            return {}
        g = ZERO
        c = next(iter(v.values())).leading_coefficient()
        for p in v.values():
            g = g.gcd(p)
            if g.is_constant():
                return v if c == 1 else {i: h / c for i, h in v.items()}
        remember(g)
        return {i: (h // g) / c for i, h in v.items()}

    # Number rows in monomial order. Use a shortest column and a rare row.
    labels = sorted(set().union(*cols))
    index = {w: i for i, w in enumerate(labels)}
    cols = [normalize({index[w]: p for w, p in v.items()}) for v in cols]
    rows = defaultdict(set)
    queue = []
    for i, v in enumerate(cols):
        for j in v:
            rows[j].add(i)
        if v:
            heappush(queue, (len(v), i))
    n = 0
    while queue:
        size, i = heappop(queue)
        v = cols[i]
        if len(v) != size:
            continue
        j = min(v, key=lambda k: (len(rows[k]), v[k].degree(), k))
        for k in v:
            rows[k].remove(i)
        p = v[j]
        remember(p)
        for l in list(rows[j]):
            w = cols[l]
            for k in w:
                rows[k].remove(l)
            q = w[j]
            g = p.gcd(q)
            factor = p // g
            if factor != 1:
                w = {k: x * factor for k, x in w.items()}
            accumulate(w, v, -(q // g))
            u = normalize(w)
            cols[l] = u
            if u:
                for k in u:
                    rows[k].add(l)
                heappush(queue, (len(u), l))
        cols[i] = {}
        n += 1
    assert not any(cols)
    obstruction = ONE
    for z in excluded:
        p = fmpq_poly(list(z))
        obstruction *= p // obstruction.gcd(p)
    return n, obstruction


def check(cols, expected, repeat=False):
    n, h = solve(cols)
    assert n == expected
    degrees = [h.degree()]
    if repeat:
        second, obstruction = solve(cols[::-1])
        assert second == n
        degrees.append(obstruction.degree())
        h = h.gcd(obstruction)
    # Species exchange replaces b by 1/b. Remove the redundant factors.
    g = h.gcd(fmpq_poly(h.coeffs()[::-1]))
    extra = {}
    for p, e in g.factor()[1]:
        if p.degree() == 1:
            root = -p[0] / p[1]
            if root not in (0, 1, -1):
                z = max(root, 1 / root, key=abs)
                if str(z) not in extra:
                    extra[str(z)] = rank(cols, z)
                    assert extra[str(z)] == n
        else:
            assert p.degree() == 2 and p[1] ** 2 < 4 * p[0] * p[2], str(p)
    return dict(rank=n, exception_degrees=degrees, reciprocal_gcd=str(g), extra=extra)


def main():
    sec, K = inputs(11)
    fixed = json.loads(Path(__file__).with_name("level_eleven.json").read_text())[
        "ratios"
    ][0]
    receipts = {}
    for r, ms in K.items():
        if r >= 3:
            receipts[f"K{r}"] = check(
                [lin(prime, quotient(m)) for m in ms], fixed["nonzero_level"][str(r)][1]
            )
    D = {
        (r, a): [lin(prime, q0(m)) for m in ms] for (r, a), ms in sec.items() if r >= 3
    }
    for (r, a), cols in sorted(D.items()):
        receipts[f"D{r},{a}"] = check(cols, fixed["D"][f"{r},{a}"][1])
    two = {
        a: [v | lin(prime, q2(m)) for v, m in zip(D[3, a], sec[3, a])]
        for a in [3, 4, 5]
    }
    for a in (3, 4):
        receipts[f"T{a}"] = check(two[a] + D[3, a - 2], fixed["rank_two"][str(a)])
    top = [v | lin(prime, fourth(m)) for v, m in zip(two[5], sec[3, 5])]
    receipts["odd"] = check(D[3, 1] + two[3] + top, fixed["rank_four"], repeat=True)
    return receipts


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
