"""Exact two-loop insertion of the ten-dimensional hexagon on eleven waves."""

from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import groupby, combinations, permutations, product
from math import factorial, prod, lcm
from pathlib import Path
from argparse import ArgumentParser
import json
import sys
import networkx as nx
import numpy as np
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = next(p for p in HERE.parents if (p / ".htp-root").exists())
sys.path.insert(0, str(ROOT / "explore/twoloop-universal"))
import twoloop as tw

sys.path.insert(0, str(ROOT / "code"))
from htk import Graph, sp_reduce


def rooted():
    for shape in tw.theta_list(5):
        th = tw.Theta(*tw.theta_graph(*shape))
        g = nx.Graph(th.edges)
        perms = list(nx.isomorphism.GraphMatcher(g, g).isomorphisms_iter())
        for r in range(10):
            orbit = sorted({p[r] for p in perms})
            if r == orbit[0]:
                yield th, r, orbit, len(perms) // len(orbit)


def operators(th, r):
    order = [i for i in range(10) if i != r] + [r]
    # Keep the edge directions of the paths in twoloop coordinates.
    # Reversals of any spoke change the integral and Wick sign in tandem.
    outputs = [v for v in range(1, 9) if v != r]
    spokes = [e for e, pair in enumerate(th.edges) if r in pair]
    legs = []
    for v in order[:-1]:
        legs.append(
            [e for e, (_, b) in enumerate(th.edges) if b == v]
            + ([11 + outputs.index(v)] if v in outputs else [])
            + [e for e, (a, _) in enumerate(th.edges) if a == v]
        )
    legs.append(spokes + list(range(11 + len(outputs), 22)))
    assert list(map(len, legs)) == [3] * 9 + [6]
    word = [(e, v) for v, L in zip(order, legs) for e in L]
    sign = 1
    for e in reversed(range(11)):
        for v in th.edges[e][::-1]:
            i = word.index((e, v))
            sign *= (-1) ** i
            word.pop(i)
    assert [e for e, v in word] == list(range(11, 22))
    return outputs, spokes, legs, sign * tw.sgn_detBC(10, th.edges, r, th.C3())


def terms(th, r):
    """Expand the integrated two-loop determinant and hexagon into three five-minors."""
    outputs, spokes, legs, orientation = operators(th, r)
    spectators = tuple(range(len(outputs), 11))
    expand = lambda i: spectators if i == r else (outputs.index(i),)
    path = {v: p for p in "ABC" for v in th.interior[p]}
    index = {v: j for p in "ABC" for j, v in enumerate(th.interior[p], 1)}
    weights = {p: F(6 - th.n[p], 7) for p in "ABC"}

    @cache
    def moment(vs):
        # Product of tail sums of uniform-simplex coordinates.
        ans = F(1)
        for p in "ABC":
            cuts = sorted(index[v] for v in vs if v and path[v] == p)
            for j, cut in enumerate(reversed(cuts)):
                ans *= F(th.n[p] - cut + j, th.n[p] + j)
        return ans

    def insertion():
        # Eliminate one incident momentum by conservation. Two copies of the
        # common path voltage have zero wedge, so only first w moments enter.
        if len(spokes) == 2:
            p = path[r]
            for i in outputs:
                yield (outputs.index(i),), (i,), weights[p] - int(path[i] == p)
                if path[i] == p and i < r:
                    yield (outputs.index(i),), (), F(1)
        else:
            assert r == 0
            for i, j in permutations(outputs, 2):
                a, b = path[i], path[j]
                c = (weights["A"] - int(a == "A")) * (weights["B"] - int(b == "B"))
                if c:
                    yield (outputs.index(i), outputs.index(j)), (i, j), -c

    spec = [(None, "top"), (None, "bot")] + [
        (i, {"A": "top", "B": "both", "C": "bot"}[path[i]]) for i in range(1, 9)
    ]
    out = Counter()
    ins = list(insertion())
    for sign, top, bot in tw.laplace_expansion(spec, 5):
        for i, j in product(range(9) if r == 0 else range(1, 9), repeat=2):
            first = [i, *top[1:]]
            second = [j, *bot[1:]]
            if len(set(first)) != 5 or len(set(second)) != 5:
                continue
            for K, vs, c in ins:
                factor = sign * c * moment(tuple(sorted((i, j) + vs)))
                for ij in product(*map(expand, first + second)):
                    a, b, d = ij[:5], ij[5:], K + spectators
                    prod_sign = tw.perm_sign(a) * tw.perm_sign(b) * tw.perm_sign(d)
                    key = tuple(sorted(tuple(sorted(minor)) for minor in (a, b, d)))
                    out[key] += factor * prod_sign
    norm = orientation * tw.c0(th.pqr, 5)
    return {k: c * norm for k, c in out.items() if c}


MULT = (3, 3, 5)


@cache
def assignments():
    return np.array(
        [
            [1 if j in first else 2 if j in second else 3 for j in range(11)]
            for first in combinations(range(11), MULT[0])
            for second in combinations(sorted(set(range(11)) - set(first)), MULT[1])
        ],
        dtype=np.int64,
    )


def colour(th, r):
    """Sum all sixteen binary-plane flows, using the unit sum of fifteen pairings."""
    outputs, spokes, legs, _ = operators(th, r)
    choices = assignments()
    values = [None] * 11 + [a[:, None] for a in choices.T]
    fixed = tuple(product(range(4), repeat=2))
    for j, p in enumerate("AB"):
        values[th.paths[p][0][0]] = np.array([x[j] for x in fixed], dtype=np.int64)[None, :]
    while any(v is None for v in values):
        start = sum(v is None for v in values)
        for row in legs[:-1]:
            if sum(values[e] is None for e in row) == 1:
                (i,) = [e for e in row if values[e] is None]
                a, b = [e for e in row if e != i]
                values[i] = values[a] ^ values[b]
        assert sum(v is None for v in values) < start
    eps = np.zeros((4,) * 3, dtype=np.int64)
    for q in permutations((1, 2, 3)):
        eps[q] = tw.perm_sign(q)
    score = np.ones((len(choices), 16), dtype=np.int64)
    for row in legs[:-1]:
        score *= eps[tuple(values[e] for e in row)]
    pairing = [1, 0, 1, 0, 3, 0, 15]
    for i in (1, 2, 3):
        m = sum(values[e] == i for e in legs[-1])
        score *= np.asarray(pairing)[m]
    color = score.sum(axis=1)
    return choices[color != 0], color[color != 0]


def canonical(k):
    # Simultaneously relabel the three determinant factors and the slots.
    def labels(minors):
        masks = [sum((1 << i) for i, m in enumerate(minors) if j in m) for j in range(11)]
        return tuple(sorted(masks)), masks, minors

    sortedmask, masks, minors = min(map(labels, permutations(k)))
    ordering = tuple(sorted(range(11), key=lambda j: masks[j]))
    sign = tw.perm_sign(ordering) * prod(
        tw.perm_sign([j for j in ordering if j in m]) for m in minors
    )
    return sortedmask, ordering, sign


def collected(th, r, p):
    """Group determinant triples by incidence masks and the colours within each mask."""
    cases, weights = colour(th, r)
    buckets = {}
    denominator = lcm(*(v.denominator for v in p.values()))
    assert sum(abs(v) * denominator for v in p.values()) * sum(map(abs, map(int, weights))) < 2**62
    for k, c in p.items():
        m, order, sign = canonical(k)
        buckets.setdefault(m, Counter())[order] += int(c * denominator) * sign
    rows = []
    for masks, mults in buckets.items():
        # Equal nonzero masks with even population count are alternating.
        groups = [
            tuple(i for i, _ in items) for m, items in groupby(enumerate(masks), key=lambda q: q[1])
        ]
        swaps = [
            (i, j)
            for g in groups
            if masks[g[0]].bit_count() % 2 == 0
            for i, j in combinations(g, 2)
        ]
        sums = np.zeros(3**11, dtype=np.int64)
        keys = np.array([3**j for j in range(11)])
        for order, n in mults.items():
            letters = cases[:, order]
            s = weights
            for i, j in swaps:
                s = s * np.sign(letters[:, j] - letters[:, i])
            for g in groups:
                if len(g) > 1:
                    letters[:, g] = np.sort(letters[:, g], axis=1)
            code = (letters - 1) @ keys
            np.add.at(sums, code, n * s)
        for code in sums.nonzero()[0]:
            word = tuple(int(code // 3**j % 3) + 1 for j in range(11))
            rows.append((masks, word, F(int(sums[code]), denominator)))
    return rows


def alternating(mom):
    """Evaluate all permutations that respect a particular colour assignment."""
    lookup = np.zeros((11,) * 5, dtype=np.int64)
    for slots in combinations(range(11), 5):
        d = int(fmpz_mat([mom[i] for i in slots]).det())
        for s in permutations(slots):
            lookup[s] = d * tw.perm_sign(s)
    groups = [range(sum(MULT[:i]), sum(MULT[: i + 1])) for i in range(3)]
    perms = np.array([sum(p, ()) for p in product(*(permutations(g) for g in groups))])
    assert int(abs(lookup).max()) ** 3 * len(perms) < 2**62
    parity = np.array(list(map(tw.perm_sign, perms)))

    @cache
    def value(masks, word):
        order = sorted(range(11), key=lambda i: word[i])
        sign = tw.perm_sign(order)
        basis = [perms[:, order.index(i)] for i in range(11)]
        result = sign * parity
        for k in range(3):
            result *= lookup[tuple(basis[j] for j in range(11) if masks[j] >> k & 1)]
        return int(result.sum())

    return value


def waves():
    mom = [
        (0, 2, 0, 1, 0),
        (-2, 1, 0, -2, 2),
        (-1, 0, 0, 0, 0),
        (0, 0, 2, 0, 0),
        (0, -2, -1, 0, -2),
        (0, 2, -2, 0, 0),
        (0, 0, -2, -1, -2),
        (-1, -1, 1, 2, -2),
        (-2, 1, 1, 0, -1),
        (-2, -1, 0, -1, -1),
    ]
    mom.append(tuple(-sum(col) for col in zip(*mom)))
    return mom


def scalar(th, r, p, mom):
    """Compare with direct Schwinger integration of the unexpanded five-by-five insertion."""
    outputs, spokes, legs, orientation = operators(th, r)
    order = outputs + [j for j in (0, 9) if j != r] + [r]
    edges = [(order.index(a), order.index(b)) for a, b in th.edges]
    sign = orientation * tw.sgn_detBC(10, th.edges, r, th.C3()) * tw.perm_sign(order[:-1])
    reduction = sp_reduce(Graph(10, edges), D=5)
    sources = {i: m for i, m in enumerate(mom[: len(outputs)])}

    def insertion(y):
        first = [[(1 if edges[e][1] == 9 else -1) * c for c in y[e]] for e in spokes]
        rows = first + mom[len(outputs) : -1]
        return sum(
            tw.perm_sign(p) * prod(rows[i][j] for i, j in enumerate(p))
            for p in permutations(range(5))
        )

    integral = sign * reduction.integrate(sources, insertion=insertion, check=1)

    @cache
    def minor(s):
        return int(fmpz_mat([mom[i] for i in s]).det())

    val = sum(c * prod(map(minor, k)) for k, c in p.items())
    assert val == integral
    return str(val)


def partitions(n, lim):
    if not n:
        yield ()
    for i in range(1, min(n, lim) + 1):
        for rest in partitions(n - i, i):
            yield (i, *rest)


def theta():
    """Trace of the sign projector before imposing relations on the two minors."""
    rows = []
    total = F(0)
    for cycles in partitions(8, 8):
        weight = (-1) ** (8 - len(cycles))
        centralizer = prod(cycles) * prod(factorial(k) for k in Counter(cycles).values())
        x = Counter({0: 1})
        e = Counter({0: 1})
        for i in cycles:
            for j, c in tuple(x.items()):
                x[j + i] += c
                x[j - i] += c
            for j, c in tuple(e.items()):
                e[j + i] -= (-1) ** i * c
        for j in range(1, 9):
            e[j] -= e[j - 1]
        col = x[0] - x[1]
        total += F(weight * col * e[5] ** 2, centralizer)
        rows.append(
            dict(cycle_type=cycles, sign=weight, centralizer=centralizer, colour=col, minor=e[5])
        )
    assert len(rows) == 22 and total == 0
    return dict(rows=rows, dimension=int(total))


def evaluate():
    mom = waves()
    assert all(sum(c) == 0 for c in zip(*mom))
    assert len(assignments()) * prod(map(factorial, MULT)) == factorial(11)
    val = alternating(mom)
    total = F(0)
    records = []
    for th, r, orbit, aut in rooted():
        p = terms(th, r)
        controls = [scalar(th, r, p, mom), scalar(th, r, p, mom[::-1])]
        rows = collected(th, r, p)
        degree = len(operators(th, r)[1])
        factor = F(1, aut * factorial(6 - degree))
        coeff = factor * sum(c * val(m, w) for m, w, c in rows)
        total += coeff
        records.append(
            dict(
                shape=th.pqr,
                orbit=orbit,
                rooted_automorphisms=aut,
                spokes=degree,
                five_minor_products=len(p),
                scalar_controls=controls,
                unit_pairing_insertion=str(coeff),
            )
        )
    assert len(records) == 17 and total == F(1850472337, 1296000)
    return dict(
        theta=theta(),
        momenta=mom,
        colour_multiplicities=MULT,
        graphs=records,
        unit_pairing_sum=str(total),
        Q2_O1=str(-total / 15),
        Q0_O3=str(total / 15),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = evaluate()
    text = json.dumps(data, indent=2) + "\n"
    path = HERE / "insertion.json"
    if parser.parse_args().write:
        path.write_text(text)
    elif path.read_text() != text:
        raise ArithmeticError("The integrated eleven-wave coefficient changed.")
    print(
        "Theta dimension",
        data["theta"]["dimension"],
        "Q2 O1",
        data["Q2_O1"],
        "Q0 O3",
        data["Q0_O3"],
    )
