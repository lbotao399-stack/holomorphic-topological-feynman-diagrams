"""Unaligned prism, from terminal periods to every signed source coefficient."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import prod
import json

from flint import fmpq, fmpq_mat
from ibp import HERE, audit, boundary, complete, identity, read_routes, targets
from one_bounds import bracket
import mzero
import star
from weights import weighted

IDS = range(286, 289)
COLUMNS = ("1", "pi^2", "zeta(3)", "pi^2 log(2)", "K")
ORD = ((1, 0), (0, 1), (1, 1), (-2, -2))
PAIR = ((1, 0), (-1, 0), (0, 1), (0, -1))
EVEN = (0, 2, 4, 6)


def read(path):
    return json.loads((HERE.parent / path).read_bytes())


def lines(path):
    return map(json.loads, (HERE.parent / path).read_bytes().splitlines())


def terminal(leaves):
    vals = {tuple(p): tuple(map(fmpq, row)) for p, row in lines("unaligned/one.jsonl")}
    assert set(vals) == leaves["mixed"] and all(len(v) == 5 for v in vals.values())
    for key in ("star", "m0", "d0"):
        evaluate = star.period if key == "star" else mzero.period
        for p in sorted(leaves[key]):
            a, b, c = evaluate(p)
            assert not c
            vals[p] = (fmpq(str(a)), fmpq(str(b)), fmpq(0), fmpq(0), fmpq(0))
    return vals


def scalar_values(leaf):
    values = dict(leaf)
    for p, b, x, y, j in read_routes():
        d = identity(b, x, y, j)
        pivot = d.pop(p)
        row = [fmpq(0)] * 5
        for v, t in d.items():
            for k, w in enumerate(values[boundary(v)[1]]):
                row[k] += w * t
        values[p] = tuple(-t / pivot for t in row)
    out = {}
    for v, *_ in targets():
        factor = prod(map(mzero.gamma, v)) / mzero.gamma(13)
        a, b, c, d, e = [factor * t for t in values[complete(v)]]
        assert 2 * c + 21 * d == 0
        out[tuple(v)] = (a, b, c, d, e)
    return out


def intervals():
    # Three alternating or positive rational bounds independent of one_bounds.
    def atan(n):
        return sum(
            Q((-1) ** i, 2 * i + 1) * (Q(1, 2 ** (2 * i + 1)) + Q(1, 3 ** (2 * i + 1)))
            for i in range(n)
        )

    pi2 = [(4 * atan(n)) ** 2 for n in (80, 81)]
    n = 160
    loglo = sum(Q(1, (k + 1) * 2 ** (k + 1)) for k in range(n))
    loghi = loglo + Q(1, 2**n)
    # Euler acceleration of the alternating cubic series, differences in [0,1].
    diff = [Q(1, (j + 1) ** 3) for j in range(n)]
    s = 0
    for i in range(n):
        s += diff[0] / 2 ** (i + 1)
        diff = [a - b for a, b in zip(diff, diff[1:])]
    zeta = [Q(4, 3) * t for t in (s, s + Q(1, 2**n))]
    K = bracket(136)
    return [(Q(1), Q(1)), pi2, zeta, (pi2[0] * loglo, pi2[1] * loghi), K]


def bounds(vec, ivs):
    a = b = Q(0)
    for v, (lo, hi) in zip(vec, ivs, strict=True):
        t = Q(str(v))
        a += t * (lo if t > 0 else hi)
        b += t * (hi if t > 0 else lo)
    return a, b


def match(leaf, scalars):
    table = weighted()
    # Compare prefix summation for all 22 observables with independent
    # elimination from the leaves upwards.
    left = [[fmpq(0)] * 5 for i in range(22)]
    right = [[fmpq(0)] * 5 for i in range(22)]
    for terms in table.values():
        for p, z in terms.items():
            for r, c in enumerate(z):
                if c:
                    for k, t in enumerate(leaf[p]):
                        left[r][k] += t * c
    for v, *rows in targets():
        for r, c in enumerate(fmpq(x) for row in rows for x in row):
            for k, t in enumerate(scalars[tuple(v)]):
                right[r][k] += t * c
    assert left == right
    return right


def geometric(coeffs, p, base):
    def cross(i, j):
        a, b = base[p[i]]
        c, d = base[p[j]]
        return a * d - b * c

    return [
        sum(
            fmpq(v[k]) * cross(0, 1) ** (6 - a - b) * cross(3, 2) ** a * cross(0, 2) ** b
            for a, b, *v in coeffs
        )
        for k in range(5)
    ]


def color(polynomials):
    colors = read("census/six_loop_colors.json")
    graphs = read("census/graphs_10.json")
    # Single word is tested by E12,E23,E34,E41. A pair of traces
    # uses E12,E34,E21,E43 in the same external order.
    outputs = {d: [fmpq(0)] * 5 for d in EVEN}
    pair = {d: [fmpq(0)] * 5 for d in range(7)}
    original = {}
    for i in IDS:
        labels = {}
        for p in permutations(range(4)):
            sign = (-1) ** sum(a > b for a, b in combinations(p, 2))
            a = geometric(polynomials[i], p, ORD)
            b = geometric(polynomials[i], p, PAIR)
            labels["".join(map(str, p))] = list(map(str, a))
            for row in colors[i]["bare"]:
                words = row["trace"]
                if not all(
                    (p[u] + len(words)) % 4 == p[v]
                    for t in words
                    for u, v in zip(t, t[1:] + t[:1])
                ):
                    continue
                for d, n in row["rank_coefficients"]:
                    weight = fmpq(sign * n, graphs[i]["aut"])
                    for k in range(5):
                        if d % 2 == 0:
                            outputs[d][k] += weight * a[k] / 64
                        pair[d][k] += weight * b[k] / 2
        original[i] = labels
    shifted = {d: list(pair[d]) for d in (2, 4, 6)}
    for k in range(5):
        assert pair[1][k] == -pair[0][k]
        shifted[2][k] -= pair[0][k] * 13 / 6 + pair[3][k] + 20 * pair[5][k]
    return outputs, pair, shifted, original


def signs(items, ivs):
    result = []
    for key, row in items.items():
        a, b = bounds(row, ivs)
        if not any(row):
            sgn = 0
        else:
            assert a * b > 0
            sgn = 1 if a > 0 else -1
        result.append([key, sgn])
    return result


def shown(table):
    return {d: list(map(str, r)) for d, r in table.items()}


def report(scalar, coeff, stats):
    stats["support"] = dict(
        Counter(" ".join(str(i) for i, t in enumerate(row) if t) for row in scalar.values())
    )
    stats["scalar_rank"] = fmpq_mat(list(scalar.values())).rank()
    stats["source_rank"] = fmpq_mat(coeff[:18]).rank()
    ivs = intervals()
    least = min(bounds(row, ivs)[0] for row in scalar.values())
    assert least > 0
    stats["min_lower_scaled_10^24"] = int(least * 10**24)
    basis = read("six-core/two.json")["286"]["basis"]
    graph = {}
    for i in IDS:
        graph[i] = [
            [a, b, *map(str, row)]
            for (a, b), row in zip(basis, coeff[(i - 286) * 6 : (i - 285) * 6], strict=True)
            if any(row)
        ]
    old, pair, shifted, labels = color(graph)
    assert all(old[d] == [t / 64 for t in coeff[18 + i]] for i, d in enumerate(EVEN))
    short = list(lines("paired-extra/smaller.jsonl"))
    prior = read("aligned/evaluate.json")["shifted_finite"]
    finite = {}
    for d, row in shifted.items():
        check = [fmpq(0)] * 5
        for i, p, w in short:
            if i not in IDS:
                continue
            for k, u in enumerate(geometric(graph[i], p, PAIR)):
                check[k] += u * fmpq(dict(w).get(d, 0))
        assert row == check
        coeffs = list(map(fmpq, prior[str(d)]))
        finite[d] = [a + b for a, b in zip(row, coeffs[:2] + [0, 0, 0])] + [coeffs[2]]
    for data, record in [("paired/contacts.json", pair), ("paired-extra/shift.json", shifted)]:
        for d in set(record).intersection(EVEN):
            check = [fmpq(0)] * 5
            for v, entries in read(data)["mixed"]["286"]:
                for k, u in enumerate(scalar[tuple(v)]):
                    check[k] += fmpq(dict(entries).get(d, 0)) * u
            assert check == record[d]
    remaining = [r for r in short if r[0] not in (286, 287, 288, 383, 384, 385)]
    assert len(remaining) == 8973 and len(set(r[0] for r in remaining)) == 3967
    return dict(
        audit=stats,
        channels=COLUMNS,
        polynomial=graph,
        original_values=labels,
        original_divided_by_64=shown(old),
        paired_divided_by_two=shown(pair),
        shifted_increment=shown(shifted),
        shifted_finite_with_pi4_last=shown(finite),
        original_signs=signs(old, ivs),
        shifted_signs=signs(shifted, ivs),
        remaining=len(remaining),
        remaining_graphs=len(set(r[0] for r in remaining)),
        full_i6_computed=False,
    )


def run():
    leaves, stats = audit()
    end = terminal(leaves)
    rows = scalar_values(end)
    coeff = match(end, rows)
    return rows, report(rows, coeff, stats)


if __name__ == "__main__":
    import sys

    rows, obj = run()
    if sys.argv[1:] == ["--scalars"]:
        for p, t in rows.items():
            print(json.dumps([p, list(map(str, t))], separators=(",", ":")))
    else:
        print(json.dumps(obj, indent=2))
