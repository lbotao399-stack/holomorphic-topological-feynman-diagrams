"""Rebuild the 555 reductions from original conductances, without the atlas code."""

from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from math import prod
from pathlib import Path
import random

from flint import fmpq as Q, fmpq_mat as Matrix

HERE = Path(__file__).resolve().parent
CIRCUIT = HERE.parents[1] / "explore/circuit-general"
CASES = CIRCUIT / "twistor-completion"


def minimum(graph):
    # Removed vertices have degree zero. Recur on the actual filled adjacency
    # and active flags, with no reliance on an eliminated-set state formula.
    adjacency = [0] * graph["nv"]
    for a, b in graph["edges"]:
        adjacency[a] |= 1 << b
        adjacency[b] |= 1 << a

    @lru_cache(None)
    def visit(adj, active):
        if sum(bool(x) for x in adj) <= 2:
            return 0
        best = 99
        for v, mask in enumerate(adj):
            if mask.bit_count() not in (2, 3):
                continue
            cost = int(mask.bit_count() == 3 and bool(active & (1 << v)))
            if cost >= best:
                continue
            remaining = list(adj)
            remaining[v] = 0
            support = active
            if support & (1 << v):
                support ^= 1 << v
                support |= mask
            todo = mask
            while todo:
                bit = todo & -todo
                todo -= bit
                i = bit.bit_length() - 1
                remaining[i] = (adj[i] ^ (1 << v)) | (mask ^ bit)
            best = min(best, cost + visit(tuple(remaining), support))
            if not best:
                break
        return best

    ans = visit(tuple(adjacency), sum(1 << v for v in graph["S0"]))
    states = visit.cache_info().currsize
    visit.cache_clear()
    return ans, states


class Tangent:
    """Rational constant and sixteen first derivatives in original resistances."""

    def __init__(self, x, grad=None):
        self.x = Q(x)
        self.grad = (Q(0),) * 16 if grad is None else grad

    def __neg__(self):
        return Tangent(-self.x, tuple(-a for a in self.grad))

    def __add__(self, y):
        if not isinstance(y, Tangent):
            return Tangent(self.x + y, self.grad)
        return Tangent(self.x + y.x, tuple(a + b for a, b in zip(self.grad, y.grad)))

    __radd__ = __add__

    def __sub__(self, y):
        return self + (-y)

    def __mul__(self, y):
        if not isinstance(y, Tangent):
            return Tangent(self.x * y, tuple(a * y for a in self.grad))
        return Tangent(
            self.x * y.x, tuple(a * y.x + self.x * b for a, b in zip(self.grad, y.grad))
        )

    __rmul__ = __mul__

    def __truediv__(self, y):
        q = self.x / y.x
        return Tangent(q, tuple((a - q * b) / y.x for a, b in zip(self.grad, y.grad)))


def original(edges, times, source):
    # Ground the last vertex, even when this vertex is a source port.
    B = Matrix([[int(i == a) - int(i == b) for i in range(11)] for a, b in edges])
    g = Matrix([[Q(int(i == j), times[j]) for j in range(16)] for i in range(16)])
    L = B.transpose() * g * B
    response = g * B * L.inv()
    flow = response * Matrix(source[:-1])
    # d y_e / d t_j is sensitivity[e,j] times y_j for every source.
    sensitivity = response * B.transpose() * g - g
    return B, flow, sensitivity, L.det() * prod(times)


def key(a, b):
    return tuple(sorted((a, b)))


def reduce_graph(row, record):
    times = [2 + (13 * i + 7 * record["index"]) % 23 for i in range(16)]
    edges = row["edges"]
    assert row["nv"] == 12 and len(edges) == 16
    ports = sorted(set(row["S0"]) - {row["O"]})
    src = [[int(a == v) - int(v == row["O"]) for a in ports] for v in range(12)]
    _, flow, sens, _ = original(edges, times, src)
    number = Tangent
    conductances = {
        key(a, b): Tangent(1) / Tangent(t, tuple(Q(int(j == i)) for j in range(16)))
        for i, ((a, b), t) in enumerate(zip(edges, times))
    }
    lam = {v: list(map(number, r)) for v, r in enumerate(src)}
    history = []
    active = set(row["S0"])
    for kind, v in record["path"]:
        neighbors = sorted(b if a == v else a for a, b in conductances if v in (a, b))
        assert (kind == "S" and len(neighbors) == 2) or (
            kind == "Y" and len(neighbors) == 3 and v not in active
        )
        if v in active:
            active.remove(v)
            active.update(neighbors)
        g = {a: conductances.pop(key(a, v)) for a in neighbors}
        total = sum(g.values())
        shares = {a: c / total for a, c in g.items()}
        inject = lam.pop(v)
        for a in neighbors:
            lam[a] = [x + shares[a] * y for x, y in zip(lam[a], inject)]
        merges = {}
        for a, b in combinations(neighbors, 2):
            added = shares[a] * g[b]
            before = conductances.get((a, b), number(0))
            conductances[a, b] = before + added
            merges[a, b] = added / (before + added)
        history.append((v, shares, inject, merges))

    vertices = sorted(lam)
    order = record["minimum"]
    assert len(vertices) == (2 if not order else 3 + order)
    assert 16 - len(conductances) == record["shares"]
    assert len(ports) == record["dipoles"]
    deg = Counter(a for e in conductances for a in e)
    if order:
        hub = max(deg, key=deg.get)
        assert deg[hub] == len(vertices) - 1 and all(
            deg[a] == 3 for a in vertices if a != hub
        )
        # Check the rim is a single cycle.
        reached = {next(a for a in vertices if a != hub)}
        for _ in vertices:
            reached.update(
                b
                for b in vertices
                if b != hub and any(key(a, b) in conductances for a in reached)
            )
        assert len(reached) == len(vertices) - 1
    ground = vertices.pop()
    n = len(vertices)
    lap = [[None] * n for a in vertices]
    assert (
        Matrix(
            [
                [
                    int(a == b) * deg[a] - int(key(a, b) in conductances)
                    for b in vertices
                ]
                for a in vertices
            ]
        ).det()
        == record["trees"]
    )
    for i, a in enumerate(vertices):
        for j, b in enumerate(vertices):
            lap[i][j] = (
                sum(c for edge, c in conductances.items() if a in edge)
                if i == j
                else -conductances.get(key(a, b), number(0))
            )
        lap[i].extend(lam[a])
    # Eliminate the remaining terminal Laplacian directly, without a tree average.
    for i in range(n):
        lap[i] = [x / lap[i][i] for x in lap[i]]
        for j in range(n):
            if j != i:
                lap[j] = [x - lap[j][i] * y for x, y in zip(lap[j], lap[i])]
    potential = {v: lap[i][n:] for i, v in enumerate(vertices)}
    potential[ground] = [number(0)] * len(ports)
    currents = {
        (a, b): [c * (x - y) for x, y in zip(potential[a], potential[b])]
        for (a, b), c in conductances.items()
    }
    for v, shares, inject, merges in reversed(history):
        back = {a: [c * z for z in inject] for a, c in shares.items()}
        for (a, b), fraction in merges.items():
            merged = currents[a, b]
            new = [fraction * z for z in merged]
            currents[a, b] = [x - y for x, y in zip(merged, new)]
            back[a] = [x - y for x, y in zip(back[a], new)]
            back[b] = [x + y for x, y in zip(back[b], new)]
        for a, values in back.items():
            currents[key(v, a)] = values if v < a else [-x for x in values]
    for i, (a, b) in enumerate(edges):
        for k, z in enumerate(currents[key(a, b)]):
            y = z if a < b else -z
            assert y.x == flow[i, k]
            assert y.grad == tuple(sens[i, j] * flow[j, k] for j in range(16))
    return 16 * len(ports)


def connectivity(row):
    # Every single-vertex deletion must leave all eleven other vertices connected.
    vertices = set(range(row["nv"]))
    assert len(set(row["S0"])) >= 2 and row["O"] in row["S0"]
    for v in vertices:
        unseen = vertices - {v}
        stack = [unseen.pop()]
        while stack:
            u = stack.pop()
            for a, b in row["edges"]:
                if u == a and b in unseen:
                    unseen.remove(b)
                    stack.append(b)
                if u == b and a in unseen:
                    unseen.remove(a)
                    stack.append(a)
        assert not unseen


def routes():
    data = json.loads((CIRCUIT / "fiveloop/enum_d3.json").read_text())["twistor"]
    graphs = data["tree"] + data["unicyclic"]
    table = json.loads((CASES / "routes.json").read_text())
    earlier = [
        json.loads(l)
        for l in (CIRCUIT / "twistor-wheel-periods/census.jsonl")
        .read_text()
        .splitlines()
    ]
    assert len(graphs) == len(earlier) == len(table["routes"]) == 555
    costs, changes, stars = Counter(), Counter(), Counter()
    states = total = tree_count = 0
    for i, (graph, row, old) in enumerate(zip(graphs, table["routes"], earlier)):
        assert i == row["index"] == old["index"]
        connectivity(graph)
        score, n = minimum(graph)
        assert score == row["minimum"]
        states += n
        costs[str(score)] += 1
        core = ("SP", "K4", "W4", "W5")[score]
        if old["core"] != core:
            changes[old["core"] + " to " + (core if score else "edge")] += 1
        stars[str(sum(k == "Y" for k, v in row["path"]))] += 1
        total += reduce_graph(graph, row)
        tree_count += row["trees"]
    assert costs == Counter(table["counts"])
    assert total == table["original_current_entries"]
    assert tree_count == table["trees"]
    return dict(
        counts=dict(costs),
        reductions=dict(changes),
        star_counts=dict(stars),
        minimum_search_states=states,
        connected_vertex_deletions=12 * len(graphs),
        trees=tree_count,
        original_currents=total,
        full_resistance_derivatives=16 * total,
    )


def parity(order):
    return (-1) ** sum(a > b for i, a in enumerate(order) for b in order[i + 1 :])


def numerators(edges, src, times):
    B, y, sensitivity, U = original(edges, times, src)
    incidence = B.tolist()
    # Orient the five independent currents with the *opposite* greedy tree.
    tree = []
    for j in range(15, -1, -1):
        trial = Matrix([incidence[i] for i in tree + [j]])
        if trial.rank() > len(tree):
            tree.append(j)
    tree.sort()
    chords = [i for i in range(16) if i not in tree]
    assert len(chords) == 5
    sigma = parity(tree + chords) * Matrix([incidence[i] for i in tree]).det()
    D = [
        [sensitivity[c, j] * y[j, k] for j in range(16)]
        for c in chords
        for k in range(3)
    ]
    assert all(sum(t * a for t, a in zip(times, row)) == 0 for row in D)
    # (-1)^(5*3 + choose(5,2)*choose(3,2)) = -1.
    normalized = [
        (-1) ** (1 + i)
        * sigma
        * U**8
        * Matrix([r[:i] + r[i + 1 :] for r in D]).det()
        / t
        for i, t in enumerate(times)
    ]
    assert len(set(map(str, normalized))) == 1
    return normalized[0]


def archive(graph, index, shift):
    record = (
        CASES / "dipole" / f"shift_{shift}.json"
        if shift
        else CASES / "cases" / f"case_{index}.json"
    )
    row = json.loads(record.read_text())
    assert graph["O"] == 0
    relabel = lambda a: (a - 1) % 12
    edges = sorted([sorted([relabel(a), relabel(b)]) for a, b in graph["edges"]])
    assert edges == row["original_edges"]
    rng = random.Random(1000 * index + 7)
    src = [[0, 0, 0] for v in range(12)]
    for a in graph["S0"]:
        if a:
            src[relabel(a)] = [rng.randint(-3, 3) for j in range(3)]
    src[11] = [-sum(column) for column in zip(*src)]
    src[5][0] += shift
    src[6][0] -= shift
    assert src == row["full_balanced_sources"]
    assert [(i, e) for i, e in enumerate(edges) if 7 in e] == [(4, [1, 7]), (9, [3, 7])]
    assert src[7] == [1, 3, -3]
    raw = gzip.decompress(record.with_suffix(".txt.gz").read_bytes())
    assert sha256(raw).hexdigest() == row["integer_sha256"]
    assert len(raw.splitlines()) == 387632
    controls = row["original_density_controls"]
    assert len(controls) == 2
    for item in controls:
        numerator = numerators(edges, src, item["resistances"])
        assert str(numerator) == item["complete_numerator"]
    return row


def dipole(shifts):
    from fractions import Fraction
    from itertools import permutations

    data = json.loads((CIRCUIT / "fiveloop/enum_d3.json").read_text())["twistor"]
    graph = (data["tree"] + data["unicyclic"])[435]
    rows = {s: archive(graph, 435, s) for s in shifts}
    targets = (0, 1, -1, 2)
    matrix = [
        [Fraction(rows[s]["channels"][w]) for w in ("0", "3", "5", "7")]
        for s in targets
    ]
    det = sum(
        parity(p) * prod(row[i] for row, i in zip(matrix, p))
        for p in permutations(range(4))
    )
    assert det
    # Recover the leading coefficient by a forward difference starting at
    # -2. The independent value at -3 is used below for the whole polynomial.
    from math import comb

    weights = ("0", "3", "5", "7")
    for w in weights:
        assert not sum(
            (-1) ** j * comb(6, j) * Fraction(rows[j - 3]["channels"][w])
            for j in range(7)
        )
    leading = [
        sum(
            (-1) ** (5 - j) * comb(5, j) * Fraction(rows[j - 2]["channels"][w])
            for j in range(6)
        )
        / 120
        for w in weights
    ]
    assert all(leading)
    polynomial = json.loads((CASES / "dipole/polynomial.json").read_text())
    assert polynomial["weights"] == list(weights) and polynomial["determinant"] == str(
        det
    )
    assert polynomial["powers_0_through_5"][5] == list(map(str, leading))
    for s, r in rows.items():
        for j, w in enumerate(weights):
            assert sum(
                s**k * Fraction(a[j])
                for k, a in enumerate(polynomial["powers_0_through_5"])
            ) == Fraction(r["channels"][w])
    for i in range(4):
        for j in range(4):
            assert sum(
                matrix[i][k] * Fraction(polynomial["inverse"][k][j]) for k in range(4)
            ) == int(i == j)
    return dict(
        shift_order=list(targets),
        determinant=str(det),
        shifts=list(shifts),
        quintic_coefficients=list(map(str, leading)),
        original_cofactors=16 * 2 * len(rows),
        sha256={str(s): r["integer_sha256"] for s, r in rows.items()},
    )


def convergence():
    audit = {}
    for n in (3, 4, 5):
        # n rim edges followed by n spokes, with the hub grounded.
        edges = [(i, (i + 1) % n) for i in range(n)] + [(i, n) for i in range(n)]
        m = 2 * n
        B = [[int(i == a) - int(i == b) for i in range(n)] for a, b in edges]
        omitted = []
        for T in combinations(range(m), n):
            if Matrix([B[i] for i in T]).det():
                omitted.append([int(i not in T) for i in range(m)])
        augmented = [[1] + v[:-1] for v in omitted]
        assert len(omitted) == (16, 45, 121)[n - 3] and Matrix(augmented).rank() == m
        worst = 0
        for code in range(1, (1 << m) - 1):
            subset = [i for i in range(m) if code & (1 << i)]
            h = len(subset) - Matrix([B[i] for i in subset]).rank()
            powers = [sum(v[i] for i in subset) for v in omitted]
            assert min(powers) == h
            rank = Matrix([r for r, j in zip(augmented, powers) if j == h]).rank()
            assert rank < m
            worst = max(worst, rank)
        audit[str(n)] = dict(
            trees=len(omitted),
            proper_subsets=(1 << m) - 2,
            full_rank=m,
            largest_saturating_rank=worst,
        )
    return audit


def arithmetic():
    """Test the annihilators and saturation directly on rational 4x4 minors."""
    from fractions import Fraction
    from itertools import permutations
    from math import gcd, lcm

    data = json.loads((CASES / "dipole/polynomial.json").read_text())
    matrix = [[Fraction(v) for v in row] for row in data["powers_0_through_5"]]
    cert = json.loads((CASES / "dipole/arithmetic.json").read_text())
    rows = cert["integral_relations"]
    dot = lambda x, y: sum(a * b for a, b in zip(x, y))
    assert all(dot(r, c) == 0 for r in rows for c in zip(*matrix))
    mod3 = [[x % 3 for x in row] for row in rows]
    assert mod3 == [[0, 0, 0, 0, 2, 0], [0, 0, 0, 0, 0, 2]]
    pairs = list(combinations(range(6), 2))
    # Independent complementary determinants from the original rational columns.
    complementary = []
    for i, j in pairs:
        kept = [k for k in range(6) if k not in (i, j)]
        complementary.append(
            parity(kept + [i, j])
            * sum(
                parity(p) * prod(matrix[k][a] for k, a in zip(kept, p))
                for p in permutations(range(4))
            )
        )
    denominator = lcm(*(v.denominator for v in complementary))
    scaled = [int(v * denominator) for v in complementary]
    primitive = [v // gcd(*scaled) for v in scaled]
    minors = [rows[0][i] * rows[1][j] - rows[1][i] * rows[0][j] for i, j in pairs]
    content = gcd(*minors)
    normalized = [v // content for v in minors]
    assert normalized == primitive or normalized == [-v for v in primitive]
    residues = [v % 3 for v in normalized]
    assert residues == [0] * 14 + [2]

    def test(c):
        return [dot(r, c) % 7 for r in rows]

    def product_at(a, h, n):
        # Compute descending powers by elementary symmetric functions.
        roots = [a + j * h for j in range(n)]
        return [
            (-1) ** i * sum(prod(t) for t in combinations(roots, i))
            for i in reversed(range(n + 1))
        ]

    def obstruction(c):
        s, t = test(c), test([0] + c)
        return (s[0] * t[1] - s[1] * t[0]) % 7

    assert obstruction([1]) == 1
    four = [[obstruction(product_at(a, h, 4)) for h in range(7)] for a in range(7)]
    five = [[test(product_at(a, h, 5)) for h in range(7)] for a in range(7)]
    assert [r[1] for r in four] == cert["four_unit_spaced"] and all(r[1] for r in four)
    assert five == cert["five_initial_by_step"] and all(any(v) for r in five for v in r)
    return dict(
        rows_mod_three=mod3,
        annihilator_content=str(content),
        primitive_minors_mod_three=residues,
        four_by_initial_and_step_mod_seven=four,
        five_nonzero_obstructions=sum(int(any(x)) for row in five for x in row),
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Verification needs Python assertions.")
    result = {
        "routes": routes(),
        "convergence": convergence(),
        "dipole": dipole(range(-3, 4)),
    }
    result["arithmetic"] = arithmetic()
    path = HERE / "2026-12-13-routes.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == result
    print(json.dumps(result, indent=2))
