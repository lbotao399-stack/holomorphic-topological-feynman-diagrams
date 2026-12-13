"""Read the original five-loop archives and certify both orderings by exact intervals."""

import argparse
import csv
from collections import Counter, defaultdict
from fractions import Fraction as R
import gzip
from hashlib import sha256
from itertools import combinations, permutations, product
import json
from math import comb, prod, gcd, lcm
from pathlib import Path
import random

from flint import fmpq as Q, fmpq_mat as M, fmpz_mat as Z
from verify_20261213_routes import minimum, original
from sympy import isprime

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1] / "explore/circuit-general"
BASE = ROOT / "twistor-completion"
FIVE = ROOT / "fiveloop"
WEIGHTS = (0, 3, 5, 7)
ZERO = (R(0),) * 4


def sources(index, row):
    rng = random.Random(index * 1000 + 7)
    assert row["O"] == 0 and row["nv"] == 12
    edges = sorted(sorted(((a - 1) % 12, (b - 1) % 12)) for a, b in row["edges"])
    src = [[0, 0, 0] for _ in range(12)]
    for v in row["S0"]:
        if v:
            src[v - 1] = [rng.randint(-3, 3) for _ in range(3)]
    src[-1] = [-sum(x) for x in zip(*src)]
    return edges, src


def width(row):
    # Greedy elimination with fill for degree <=2 is exact for the bound 2.
    # The separate finite minimum search witnesses width <=3.
    adj = {i: set() for i in range(12)}
    for u, v in row["edges"]:
        adj[u].add(v)
        adj[v].add(u)
    while adj:
        v = min(adj, key=lambda j: len(adj[j]))
        if len(adj[v]) >= 3:
            return 3
        neighbors = adj.pop(v)
        for u in neighbors:
            adj[u].discard(v)
            adj[u].update(neighbors - {u})
    return 2


def density(edges, src):
    for times in (list(range(2, 18)), [2 + 7 * i % 19 for i in range(16)]):
        B, y, sens, _ = original(edges, times, src)
        D = M(
            [
                [sens[e, j] * y[j, k] for j in range(16)]
                for e in range(16)
                for k in range(3)
            ]
        )
        if D.rank() == 15:
            return "full"
    # All voltage-preserving directions on the affine conserved-current space.
    C, n = Z([list(map(int, r)) for r in B.transpose().tolist()]).nullspace()
    assert n == 5
    constraints = [
        [C[e, i] * C[e, j] for e in range(16)] for i in range(5) for j in range(i + 1)
    ]
    constraints += [
        [y[e, k] * C[e, i] for e in range(16)] for i in range(5) for k in range(3)
    ]
    if M(constraints).rank() < 16:
        return "fixed shift"
    # With two parallel paths, test independence of the first currents as
    # affine coordinates on conserved flows. Collinear injections then
    # give a nontrivial determinant identity by equal voltage drops.
    neighbors = [
        {b if a == v else a for a, b in edges if v in (a, b)} for v in range(12)
    ]
    for u, v in combinations(range(12), 2):
        if (
            len(neighbors[u]) != 2
            or neighbors[u] != neighbors[v]
            or M([src[u], src[v]]).rank() != 1
        ):
            continue
        w = min(neighbors[u])
        e, f = (edges.index(sorted((a, w))) for a in (u, v))
        if M([[C[j, i] for i in range(n)] for j in (e, f)]).rank() == 2:
            return "parallel paths"
    raise ArithmeticError("No independent zero proof")


def rational_archive():
    result = {}
    controls = {}

    def put(row, k, Y):
        i = row["index"]
        assert i not in result and len(Y) == 16
        result[i] = (R(k), R(0), R(0), R(0))
        controls[i] = M(Y)

    for row in json.loads((ROOT / "five-loop-twistor-sp/kernels.json").read_text()):
        put(row, row["K"], row["currents"])
    assert len(result) == 85
    for path in sorted((ROOT / "five-loop-twistor-polynomial").glob("bare_*.json")):
        r = json.loads(path.read_text())
        archive = json.loads(
            path.with_name(path.name.replace("bare_", "current_")).read_text()
        )
        assert archive["index"] == r["index"] and archive["bare"] == r["bare"]
        put(r, r["bare"], archive["original_first_currents"])
    assert len(result) == 113
    return result, controls


def historical(quick):
    values, controls = rational_archive()
    rows = json.loads((FIVE / "enum_d3.json").read_text())["twistor"]
    rows = rows["tree"] + rows["unicyclic"]
    assert len(rows) == 555
    # Enumerate cases only once. Any later arrivals wait for a fresh review.
    files = sorted(
        p
        for d in (
            BASE / "cases",
            ROOT / "twistor-wheel-periods",
            ROOT / "twistor-linear-height",
        )
        for p in d.glob("case_*.json")
    )
    slots = nonzero = 0
    for path in files:
        row = json.loads(path.read_text())
        i = row["index"]
        edges, src = sources(i, rows[i])
        assert i not in values and row["original_edges"] == edges
        assert row.get("full_balanced_sources", row.get("sources")) == src
        assert row["core"] == rows[i]["core"] and row.get("remaining_integrals", 0) == 0
        assert set(map(int, row["channels"])) <= set(WEIGHTS)
        values[i] = tuple(R(row["channels"].get(str(k), "0")) for k in WEIGHTS)
        primes = row["primes"]
        bound = int(
            row["height_bound"]
            if "height_bound" in row
            else row["height_certificate"]["coefficient_bound"]
        )
        assert len(set(primes)) == len(primes) and prod(primes) > 2 * bound
        denominator = int(
            row["cleared_denominator"]
            if "cleared_denominator" in row
            else row["height_certificate"]["denominator"]
        )
        assert denominator > 0 and all(isprime(p) and denominator % p for p in primes)
        if not quick:
            payload = gzip.decompress(path.with_suffix(".txt.gz").read_bytes())
            assert sha256(payload).hexdigest() == row["integer_sha256"]
            assert payload.count(b"\n") == row["interpolation_nodes"]
            elements = list(map(int, payload.splitlines()))
            assert (
                len(elements) == row["interpolation_nodes"]
                and sum(map(bool, elements)) == row["nonzero_coefficients"]
            )
            assert max(map(abs, elements)) <= bound
        slots += row["interpolation_nodes"]
        nonzero += row["nonzero_coefficients"]
    pattern = Counter()
    methods = defaultdict(list)
    for i, g in enumerate(rows):
        edges, src = sources(i, g)
        level, _ = minimum(g)
        w = width(g)
        assert level == {"SP": 0, "B": 0, "R1": 1, "R2": 2, "R3": 3}[g["cls"]]
        assert level in range(4) and (w == 2) == (g["core"] == "SP")
        kind = density(edges, src)
        if kind != "full":
            methods[kind].append(i)
            assert values.get(i, ZERO) == ZERO
            values[i] = ZERO
        if i in controls:
            B = M([[int(a == v) - int(b == v) for v in range(12)] for a, b in edges])
            assert B.transpose() * controls[i] == M(src) * Q(str(values[i][0]))
        if i not in values:
            top = "missing"
        elif kind == "full":
            support = tuple(k for k, x in zip(WEIGHTS, values[i]) if x)
            assert support == WEIGHTS[: level + 1], (i, support, level)
            top = str(support[-1])
        else:
            top = "zero"
        pattern[(w, level, top)] += 1
    info = dict(
        count=len(values),
        missing=sorted(set(range(555)) - set(values)),
        period_pattern=[[w, k, s, n] for (w, k, s), n in sorted(pattern.items())],
        zero_witnesses=dict(methods),
        archived_slots=slots,
        nonzero_slots=nonzero,
        checked_first_current_equations=len(controls) * 12 * 3,
    )
    return values, info


def euler_maclaurin(s):
    degree, start = 44, 48
    bernoulli = [R(1)]
    for k in range(1, degree + 1):
        bernoulli.append(
            -sum(comb(k + 1, i) * b for i, b in enumerate(bernoulli)) / (k + 1)
        )
    total = (
        sum(R(1, n**s) for n in range(1, start))
        + R(1, (s - 1) * start ** (s - 1))
        + R(1, 2 * start**s)
    )

    def factor(k):
        return R(comb(s + k - 2, k - 1), k * start ** (s + k - 1))

    total += sum(bernoulli[k] * factor(k) for k in range(2, degree + 1, 2))
    error = sum(comb(degree, i) * abs(b) for i, b in enumerate(bernoulli)) * factor(
        degree
    )
    return total - error, total + error


def alternating(s):
    depth = 176
    terms = [R(1, n**s) for n in range(1, depth + 1)]
    v = R(0)
    for k in range(1, depth + 1):
        assert 0 < terms[0] <= 1
        v += terms[0] / (2**k)
        terms = [a - b for a, b in zip(terms, terms[1:])]
    q = R(2 ** (s - 1), 2 ** (s - 1) - 1)
    return v * q, (v + R(1, 2**depth)) * q


def bounds(value, zeta):
    lo = hi = value[0]
    for c, (a, b) in zip(value[1:], zeta):
        lo += c * (a if c > 0 else b)
        hi += c * (b if c > 0 else a)
    assert (lo == hi == 0 and value == ZERO) or lo > 0 or hi < 0
    return lo, hi


def ordering(values, zeta, absolute):
    classes = defaultdict(list)
    for i, v in sorted(values.items()):
        if absolute and bounds(v, zeta)[1] < 0:
            v = tuple(-c for c in v)
        classes[v].append(i)
    rows = sorted((bounds(v, zeta), ids) for v, ids in classes.items())
    gaps = [(b[0][0] - a[0][1], a[1], b[1]) for a, b in zip(rows, rows[1:])]
    gap, before, after = min(gaps)
    assert gap > 0
    scale = 10**35
    assert int(gap * scale) > 0
    return dict(
        distinct=len(rows),
        ties=[ids for _, ids in rows if len(ids) > 1],
        strict_min_gap_lower_numerator=int(gap * scale),
        denominator=scale,
        minimum_lower_pair=[before, after],
        ordered_classes=[ids for _, ids in rows],
    )


def evaluate(values, info):
    z1, z2 = ([fn(s) for s in WEIGHTS[1:]] for fn in (euler_maclaurin, alternating))
    for (a, b), (c, d) in zip(z1, z2):
        assert max(a, c) < min(b, d)
    for key, absolute in [("signed", False), ("absolute", True)]:
        info[key] = ordering(values, z1, absolute)
        independent = ordering(values, z2, absolute)
        assert info[key]["ordered_classes"] == independent["ordered_classes"]
    info["signs"] = dict(
        Counter(
            "zero" if v == ZERO else "positive" if bounds(v, z1)[0] > 0 else "negative"
            for v in values.values()
        )
    )
    data = json.dumps(
        [[i, *map(str, v)] for i, v in sorted(values.items())], separators=(",", ":")
    )
    info["values_sha256"] = sha256(data.encode()).hexdigest()
    return info


def primitive(v):
    d = lcm(*(x.denominator for x in v))
    z = tuple(int(d * x) for x in v)
    g = gcd(*z)
    if next(x for x in z if x) < 0:
        g = -g
    return tuple(x // g for x in z)


def determinant(vectors):
    return sum(
        (-1) ** sum(a > b for j, a in enumerate(p) for b in p[j + 1 :])
        * prod(row[j] for row, j in zip(vectors, p))
        for p in permutations(range(len(vectors)))
    )


def mixed(values):
    by_dim = {k: {} for k in range(1, 5)}
    for i, v in sorted(values.items()):
        if v != ZERO:
            by_dim[max(j for j, x in enumerate(v) if x) + 1][i] = primitive(v)
    # Rational-only rows are all nonzero multiples. Retain one for testing,
    # restore every choice when counting independent subsets.
    pool = {min(by_dim[1]): (1, 0, 0, 0)}
    checks = Counter()
    for dim in [2, 3, 4]:
        pool.update(by_dim[dim])
        for i, j in combinations(by_dim[dim], 2):
            a, b, c, d = pool[i]
            e, f, g, h = pool[j]
            p = a * f - b * e
            if dim == 2:
                assert p, (dim, i, j)
                checks["two_row_determinants"] += 1
                continue
            q = a * g - c * e
            r = b * g - c * f
            if dim == 3:
                for k, (u, v, w, _) in pool.items():
                    if k != i and k != j:
                        assert p * w - q * v + r * u, (dim, i, j, k)
                checks["three_row_determinants"] += len(pool) - 2
                continue
            fac = [p, q, a * h - d * e, r, b * h - d * f, c * h - d * g]
            F = max(range(6), key=lambda z: abs(fac[z]))
            assert fac[F], (dim, i, j)
            x, y = tuple(combinations(range(4), 2))[F]
            z, t = (k for k in range(4) if k not in (x, y))
            P = pool[i]
            S = pool[j]
            A = P[x] * S[z] - P[z] * S[x]
            B = P[y] * S[z] - P[z] * S[y]
            C = P[x] * S[t] - P[t] * S[x]
            D = P[y] * S[t] - P[t] * S[y]
            seen = {}
            for k, V in pool.items():
                if k == i or k == j:
                    continue
                X = fac[F] * V[z] - A * V[y] + B * V[x]
                Y = fac[F] * V[t] - C * V[y] + D * V[x]
                G = gcd(X, Y)
                assert G, (dim, i, j, k)
                if (X or Y) < 0:
                    G = -G
                tup = (X // G, Y // G)
                assert tup not in seen, (dim, i, j, k, seen.get(tup))
                seen[tup] = k
            checks["four_row_pairs"] += 1
            checks["distinct_minor_pairs"] += len(seen)
    sizes = [len(by_dim[k]) for k in range(1, 5)]
    counts = Counter()
    for choice in product(*(range(k + 1) for k in range(1, 5))):
        if all(sum(choice[:k]) <= k for k in range(1, 5)):
            counts[sum(choice)] += prod(comb(n, r) for n, r in zip(sizes, choice))
    witnesses = []
    for k in range(1, 5):
        ids = list(by_dim[k])[:k]
        assert len(ids) == k
        det = determinant([values[i][:k] for i in ids])
        assert det
        witnesses.append(dict(graphs=ids, determinant=str(det)))
    return dict(
        rows_by_dimension=sizes,
        independent_subsets=[counts[k] for k in range(1, 5)],
        full_size_subsets=comb(sum(sizes), 4),
        witnesses=witnesses,
        checks=dict(checks),
    )


def compare(values, info, table, intervals, cert):
    data = json.loads((FIVE / "enum_d3.json").read_text())["twistor"]
    rows = data["tree"] + data["unicyclic"]
    imported = {}
    for row in csv.DictReader(table.splitlines()):
        i = int(row["original_index"])
        assert i not in imported and (row["core"], row["classification"]) == (
            rows[i]["core"],
            rows[i]["cls"],
        )
        imported[i] = tuple(
            map(R, (row["rational"], row["zeta3"], row["zeta5"], row["zeta7"]))
        )
    assert imported == values
    assert cert["period_minors"] == info["mixed_rank"]["witnesses"]
    assert sha256(intervals.encode()).hexdigest() == cert["intervals_sha256"]
    order = []
    D = int(cert["denominator"])
    z = [euler_maclaurin(s) for s in WEIGHTS[1:]]
    for row in csv.DictReader(intervals.splitlines()):
        i = int(row["index"])
        lo, hi = bounds(values[i], z)
        l, h = int(row["lower_numerator"]), int(row["upper_numerator"])
        assert l <= lo * D <= hi * D <= h and l * h > 0
        order.append((min(abs(l), abs(h)), max(abs(l), abs(h)), i))
    expected = info["absolute"]["ordered_classes"]
    assert expected[0] == cert["zero_indices"]
    assert expected[1:] == [[i] for _, _, i in order]
    assert cert["nonzero"] == len(order) and cert["pair_comparisons"] == comb(
        len(order), 2
    )
    gaps = [(y[0] - x[1], x[2], y[2]) for x, y in zip(order, order[1:])]
    gap, a, b = min(gaps)
    assert gap > 0 and gap == int(cert["minimum_separation_lower_numerator"])
    assert [a, b] == cert["minimum_bound_pair"] and order[0][0] == int(
        cert["minimum_absolute_lower_numerator"]
    )
    assert cert["total"] == len(values)
    groups = [Counter() for _ in range(4)]
    for i, v in values.items():
        level = {"SP": 0, "B": 0, "R1": 1, "R2": 2, "R3": 3}[rows[i]["cls"]]
        groups[level][
            "zero" if v == ZERO else "positive" if bounds(v, z)[0] > 0 else "negative"
        ] += 1
    assert groups == cert["counts_by_minimum"]
    return dict(
        enclosed_intervals=len(order),
        absolute_pair_comparisons=comb(len(order), 2),
        counts_by_minimum=[dict(c) for c in groups],
    )


def review(partial=False, quick=False):
    values, info = historical(quick)
    evaluate(values, info)
    info["mixed_rank"] = mixed(values)
    if not partial:
        assert len(values) == 555
        assert info["mixed_rank"]["rows_by_dimension"] == [109, 196, 167, 61]
        assert info["mixed_rank"]["independent_subsets"] == [
            533,
            135892,
            19070338,
            926849433,
        ]
        assert info["signs"]["zero"] == 22
        assert all(info[k]["distinct"] == 534 for k in ("signed", "absolute"))
        info["comparison"] = compare(
            values,
            info,
            (BASE / "kernels.csv").read_text(),
            (BASE / "intervals.csv").read_text(),
            json.loads((BASE / "separation.json").read_text()),
        )
    return values, info


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--partial",
        action="store_true",
        help="test only available archives without using final tables",
    )
    parser.add_argument(
        "--quick",
        action="store_true",
        help="omit reading packed arrays, for development only",
    )
    parser.add_argument(
        "--write", action="store_true", help="save the complete 555-row review"
    )
    args = parser.parse_args()
    if not __debug__ or (args.write and (args.partial or args.quick)):
        raise RuntimeError("A saved review needs every check and Python assertions.")
    _, info = review(args.partial, args.quick)
    path = HERE / "2026-12-13-historical.json"
    if args.write:
        path.write_text(json.dumps(info, indent=2) + "\n")
    elif not args.partial and not args.quick:
        assert info == json.loads(path.read_text())
    for key in ("signed", "absolute"):
        info[key].pop("ordered_classes")
    print(json.dumps(info, indent=2))
