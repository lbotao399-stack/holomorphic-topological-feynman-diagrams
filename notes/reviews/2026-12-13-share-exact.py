"""Independent scalar-length coordinates and exact checks of sparse share quotients."""

from collections import Counter, defaultdict
from functools import lru_cache
from itertools import product
from math import prod, gcd, lcm
from types import SimpleNamespace
import importlib
import json
import sys
from flint import fmpz_mpoly_ctx, fmpz_mat, fmpq_mat, fmpq as Q

from verify_20261213_bulk3_angular import DATA, BULK, check, digest, incidence

sys.path.insert(0, str(BULK))
import share_exact as solver
from minor import SparseEngine

ground = importlib.import_module("2026-12-13-share-ranks")


def pack(p):
    return sum(5**i * a for i, a in enumerate(p))


def decode(j):
    return tuple(j // 5**i % 5 for i in range(4))


def combinatorics():
    # Introduce auxiliary labelled factors, counting subsets by cardinality.
    cases = [(d, a) for d in range(5) for a in range(d + 1)]
    bins = {
        (d, a): Counter(a + sum(bits) for bits in product((0, 1), repeat=4 - d))
        for d, a in cases
    }
    mass = terms = total = 0
    for axis in product(cases, repeat=4):
        degrees, powers = zip(*axis)
        v = solver.row(degrees, [(powers, 1)])
        wanted = {
            pack(k): prod(bins[da][b] for da, b in zip(axis, k))
            for k in product(*(bins[da] for da in axis))
        }
        check(v == wanted, "Labelled choice count")
        terms += len(v)
        mass += sum(v.values())
        total += 1
    return dict(rows=total, terms=terms, choices=mass)


def rational_quotient():
    # Triangular relations spanning several minimal and maximal slot positions.
    # Read the independent rational solution by dense row reduction on reversed slots.
    D = {
        4: {4: 3, 3: -5, 1: 2},
        10: {10: 5, 4: 7, 3: -19},
        203: {203: 7, 10: 17, 4: 13, 0: -1},
        602: {602: 11, 203: -23, 10: 7, 0: -3},
        624: {624: 13, 621: -9, 602: -3, 601: 11, 1: 17},
    }
    dense = fmpq_mat(
        [
            [D[i].get(j, 0) for j in reversed(range(625))]
            for i in sorted(D, reverse=True)
        ]
    )
    r, rank = dense.rref()
    check(rank == len(D), "Quotient pivots")
    slots = [j for j in range(625) if j not in D]
    basis = {j: {k: Q(1)} for k, j in enumerate(slots)}
    for k, i in enumerate(sorted(D, reverse=True)):
        basis[i] = {m: -r[k, 624 - j] for m, j in enumerate(slots) if r[k, 624 - j]}
    den = lcm(*(int(x.q) for row in basis.values() for x in row.values()))
    vals = {i: {k: int(den * x) for k, x in row.items()} for i, row in basis.items()}
    high = max(abs(x) for row in vals.values() for x in row.values())
    bits = high.bit_length() + 43
    expected = [
        sum(c * (1 << (bits * k)) for k, c in vals[i].items()) for i in range(625)
    ]
    test = solver.residue(D)
    for i in range(625):
        check(
            test(((4,) * 4, ((decode(i), 1),))) == expected[i],
            "Dense quotient coordinate",
        )
    failures = 0
    for x in D.values():
        key = tuple((decode(i), v) for i, v in x.items())
        check(test(((4,) * 4, key)) == 0, "True relation")
        for i in slots:
            check(
                test(((4,) * 4, key + ((decode(i), -1),))) == -expected[i] != 0,
                "Missed perturbation",
            )
            failures += 1
    v = test(((0,) * 4, (((0,) * 4, -(2**27 - 1)),)))
    weights = solver.row((0,) * 4, [((0,) * 4, -(2**27 - 1))])
    check(v == sum(c * expected[j] for j, c in weights.items()) != 0, "Upper mass")
    return dict(
        pivots=rank,
        free=len(slots),
        denominator=den,
        width=bits,
        high=high,
        perturbations=failures,
        extreme_mass=sum(map(abs, weights.values())),
    )


def monomials(P):
    for j in range(len(P)):
        yield tuple(map(int, P.monomial(j))), int(P.coefficient(j))


def direct(chart, tree):
    # Ordinary shares from the outset, in reversed order of chains.
    chains, core, marks, parts, chords = chart
    C = fmpz_mpoly_ctx.get(tuple(f"x{i}" for i in range(16)))
    r = C.gens()
    w = [None] * 16
    for i, edges in enumerate(parts):
        if i in marks:
            j = marks.index(i)
            w[edges[0]] = r[i] * r[12 + j]
            w[edges[1]] = r[i] * (1 - r[12 + j])
        else:
            w[edges[0]] = r[i]
    g = solver.Graph(12, DATA[116]["edges"])
    src = [[0] * 3 for _ in range(8)] + [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1] * 3]
    E = SparseEngine.__new__(SparseEngine)
    E.max_terms = 500000
    proxy = SimpleNamespace(n=5, N=16, C=g.cycle_matrix(tree))
    f = [[int(x) for x in z] for z in solver.tree_flow(g, src, tree)]
    return solver.current_minor.numerator(
        proxy, src, f, edge_times=w, determinant=E._determinant
    )


def chart_points(chart, P):
    chains, core, marks, parts, chords = chart
    C = fmpz_mpoly_ctx.get(tuple("xyzt"))
    signs = []
    for k in range(2):
        lengths = [1 + (j + 1 + 2 * k) ** 2 + (k + 1) * j * j for j in range(12)]
        coeff = Counter()
        values = {(i, d): w**d for i, w in enumerate(lengths) for d in range(5)}
        for p, c in monomials(P):
            coeff[p[12:]] += c * prod(values[(i, a)] for i, a in enumerate(p[:12]))
        shape = C.from_dict(dict(coeff))
        t = list(map(Q, lengths))
        A = incidence(core, list(range(8)))
        B = fmpq_mat([[v / w for v in row] for row, w in zip(A, t)])
        U = (fmpq_mat(A).transpose() * B).det() * prod(t)
        weight = prod(t) * prod(t[j] for j in marks) / U**8
        for s in product(range(-2, 3), repeat=4):
            val = ground.grounded(chart, t, tuple(map(Q, s)))
            check(abs(shape(*s) * weight) == abs(val), "Grounded grid")
            if val:
                signs.append(int(shape(*s) * weight / val))
    check(len(set(signs)) == 1, "Sign change on interpolation grid")
    return dict(points=2 * 5**4, nonzero=len(signs), orientation=signs[0])


def ordinary_rows(P):
    prior = None
    for p, c in monomials(P):
        if p[:12] != prior:
            if prior is not None:
                yield prior, vals
            vals = {}
            prior = p[:12]
        check(max(p[12:]) <= 4, "Ordinary share degree")
        vals[pack(p[12:])] = c
    yield prior, vals


@lru_cache(None)
def direct_terms(degrees, exponents):
    z = fmpz_mpoly_ctx.get(tuple("xyzt")).gens()
    p = prod(x**a * (1 - x) ** (d - a) for x, d, a in zip(z, degrees, exponents))
    return [(pack(k), v) for k, v in monomials(p)]


def graph():
    record = next(
        r
        for r in json.loads((BULK / "path_bare.json").read_bytes())["rows"]
        if r["index"] == 116
    )
    chart = ground.compress(DATA[116])
    chains, core, marks, parts, chords = chart
    tree = tuple(record["tree"])
    P = direct(chart, tree)
    sample = chart_points(chart, P)
    ratio = solver.collect(116, tree)
    raw = {}
    grouping = defaultdict(list)
    other = sorted(p[0] for p in parts if len(p) == 1)
    for p, v in monomials(ratio):
        old = [0] * 16
        for j, e in enumerate(other):
            old[e] = p[j]
        for j, e in enumerate(marks):
            a, b = parts[e]
            old[a] = p[12 + j]
            old[b] = p[8 + j] - old[a]
        check(min(old) >= 0 and sum(old) == 24, "Original degree")
        raw[tuple(old)] = v
        totals = tuple(sum(old[e] for e in chain) for chain in parts)
        grouping[totals].append((p[12:], v))
    check(len(raw) == len(ratio) == record["original"]["terms"], "Original terms")
    check(
        digest([[k, str(v)] for k, v in sorted(raw.items())])
        == record["original"]["sha256"],
        "Original coefficients",
    )
    del raw
    rays = set()
    generated = Counter()
    for p, row in ordinary_rows(P):
        d = tuple(p[e] for e in marks)
        val = Counter()
        terms = grouping.pop(p)
        factor = gcd(*(v for _, v in terms))
        if max(terms)[1] < 0:
            factor = -factor
        generated[
            (d, tuple(sorted(((a, v // factor) for a, v in terms), reverse=True)))
        ] += 1
        for exps, c in terms:
            for key, n in direct_terms(d, exps):
                val[key] += c * n
        check(row == {i: v for i, v in val.items() if v}, "Ordinary polynomial")
        unit = gcd(*row.values()) * (1 if row[max(row)] > 0 else -1)
        rays.add(tuple(sorted((i, v // unit) for i, v in row.items())))
    check(not grouping, "Excess groups")
    slots = sorted(set(i for ray in rays for i, v in ray))
    dense = fmpz_mat(
        [[rec.get(j, 0) for j in slots] for rec in map(dict, sorted(rays))]
    )
    rank = dense.rank()
    keys = list(solver.grouped(ratio))
    check(Counter(keys) == generated, "Exact normalized groups")
    basis = {}
    solver.sparse_basis((solver.row(*k) for k in sorted(set(keys))), basis)
    check(len(basis) == rank == 65, "Dimensions")
    check_rows = solver.residue(basis)
    check(all(check_rows(k) == 0 for k in keys), "Packed test")
    m = max(sum(abs(v) for _, v in terms) for _, terms in keys)
    check(m < 2**27, "Height")
    return dict(
        index=116,
        ordinary_terms=len(P),
        ratio_terms=len(ratio),
        groups=len(keys),
        rays=len(rays),
        slots=len(slots),
        rank=rank,
        max_mass=m,
        original=record["original"]["sha256"],
        grid=sample,
        primitive_rows=digest(sorted(rays)),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            dict(
                combinatorics=combinatorics(),
                quotient=rational_quotient(),
                graph=graph(),
            ),
            indent=1,
            sort_keys=True,
        )
    )
