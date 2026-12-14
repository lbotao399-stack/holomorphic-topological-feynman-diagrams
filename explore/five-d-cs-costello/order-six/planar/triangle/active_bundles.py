"""Three parallel splittings on the five-vertex elementary orbits."""

from collections import defaultdict
from functools import cache
from itertools import permutations, product
from math import prod
import json
from flint import fmpq as Q, fmpq_mat as Mat
from active_poles import eval_poly, orbits
from tri import chord, diags, orientation


def ground(T):
    orders = []
    for p in permutations(range(1, 5)):
        f = {0: 5, 1: 5, 2: 5, 3: 0, **dict(zip(range(4, 8), p))}
        links = [chord(tuple(map(f.get, e))) for e in diags(T)]
        orders.append((tuple(sorted(set(links))), p, links))
    graph, p, links = min(orders)
    assert len(graph) == 12
    buckets = [[i for i, k in enumerate(links) if k == e] for e in graph]
    assert sorted(map(len, buckets)) == [1] * 9 + [2] * 3
    return graph, buckets


@cache
def quadrature():
    # Integrate polynomials even about 1/2, separately of degree <=6
    # and of total degree <=10. All other parities have zero average.
    powers = [p for p in product(range(4), repeat=3) if sum(p) <= 5]
    moments = Mat([[prod(Q(1, 2 * k + 1) for k in p)] for p in powers])
    W = Mat(
        [
            [prod(Q(x, 4) ** (2 * k) for x, k in zip(r, p)) for r in powers]
            for p in powers
        ]
    ).solve(moments)
    rows = []
    for i, r in enumerate(powers):
        signs = list(product(*[(x, -x) if x else (0,) for x in r]))
        if W[i, 0]:
            for t in signs:
                rows.append((tuple(Q(x + 4, 8) for x in t), W[i, 0] / len(signs)))
    assert all(
        sum(w * prod((2 * x - 1) ** (2 * k) for x, k in zip(t, p)) for t, w in rows)
        == moments[i, 0]
        for i, p in enumerate(powers)
    )
    return rows


def totals(graph, t):
    w = dict(zip(graph, t))

    def entry(i, j):
        return (
            sum(v for e, v in w.items() if i in e)
            if i == j
            else -w.get(chord((i, j)), 0)
        )

    return [
        Mat([[entry(i, j) for j in range(start, 5)] for i in range(start, 5)]).det()
        for start in (0, 1)
    ]


def marginal(T, buckets, t, regularize):
    fixed = [None] * 15
    pairs = []
    jac = Q(1)
    for k, indices in enumerate(buckets):
        if len(indices) == 1:
            fixed[indices[0]] = t[k]
        else:
            pairs.append((k, *indices))
            jac *= t[k]
    total = Q(0)
    for values, w in quadrature():
        for x, (h, i, j) in zip(values, pairs):
            fixed[i] = x * t[h]
            fixed[j] = (1 - x) * t[h]
        total += w * eval_poly(T, fixed, regularize)
    return jac * orientation(T) * total


def specialize(graph, which):
    t = [Q(1 + (i * 13 + i * i * 5) % 37) for i in range(12)]
    if which == "positive":
        return t
    j = int(which == "D")
    assert graph[0] == (0, 1)
    t[0] = 0
    a = totals(graph, t)[j]
    t[0] = 1
    b = totals(graph, t)[j] - a
    t[0] = -a / b
    h = totals(graph, t)
    assert a and b and not h[j] and h[1 - j]
    return t


def main():
    groups = defaultdict(list)
    for T, members in orbits():
        graph, buckets = ground(T)
        groups[graph].append((T, buckets, members))
    assert len(groups) == 5
    answer = []
    for graph, family in sorted(groups.items()):
        tests = []
        for which in ("positive", "U", "D"):
            t = specialize(graph, which)
            coeffs = [
                24 * len(members) * marginal(T, buckets, t, which == "U")
                for T, buckets, members in family
            ]
            assert sum(coeffs)
            tests.append(
                dict(
                    test=which,
                    first=str(t[0]),
                    numerators=[str(c) for c in coeffs],
                    total=str(sum(coeffs)),
                )
            )
        answer.append(
            dict(
                graph=["".join(map(str, e)) for e in graph],
                roots=[m[0] for _, _, m in family],
                tests=tests,
            )
        )
    print(json.dumps(dict(nodes=len(quadrature()), classes=answer), indent=2))


if __name__ == "__main__":
    main()
