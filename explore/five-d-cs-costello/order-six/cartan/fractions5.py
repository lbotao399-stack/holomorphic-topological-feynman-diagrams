"""Exact mark integration on five-loop graphs. Certify ranks with rigorous real balls."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from itertools import combinations, product
import json
from math import comb, prod
from pathlib import Path

from flint import arb, arb_mat, ctx, fmpq as Q, fmpq_mat, fmpq_mpoly_ctx, fmpz_mat
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher

from soft import bracket, mom, parity

HERE = Path(__file__).resolve().parent
POLY = fmpq_mpoly_ctx.get(("x", "y", "z"))
X = POLY.gens()
ZERO = POLY.constant(0)
ONE = POLY.constant(1)


def quadrant(a, b):
    """Lower limits sqrt(a),sqrt(b). All rational parameters are strictly positive."""
    A, B = arb(a).sqrt(), arb(b).sqrt()

    @cache
    def edge(C, L, m, p):
        # Integral from sqrt(L) to infinity of t^(-2m)(C+t^2)^(-p).
        x = arb(L).sqrt()
        end = x / (C + L) ** p
        if m:
            return (end / L**m - 2 * p * edge(C, L, m - 1, p + 1)) / (2 * m - 1)
        if p == 1:
            return (arb(C).sqrt() / x).atan() / arb(C).sqrt()
        return ((2 * p - 3) * edge(C, L, 0, p - 1) - end * (C + L)) / ((2 * p - 2) * C)

    @cache
    def value(m, n, p=2):
        if m:
            return (
                A / a**m * edge(1 + a, b, n, p) - 2 * p * value(m - 1, n, p + 1)
            ) / (2 * m - 1)
        if n:
            return (
                B / b**n * edge(1 + b, a, m, p) - 2 * p * value(m, n - 1, p + 1)
            ) / (2 * n - 1)
        outer = arb.pi() / 2 if p == 2 else (2 * p - 4) * value(0, 0, p - 1)
        return (outer - A * edge(1 + a, b, 0, p - 1) - B * edge(1 + b, a, 0, p - 1)) / (
            2 * p - 2
        )

    return value


def unmarked(lengths, positions):
    """Return all three moments of M+M_i. Positions are (flag, mark, upstream)."""
    sectors = []
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        a, b = lengths[i] / lengths[j], lengths[i] / lengths[k]
        sectors.append((i, j, k, a, b, quadrant(a, b)))

    @cache
    def direct(powers):
        # powers in the affected flag fractions, independent of the other variables.
        result = [arb(0)] * 3
        for exponents in product(*[(0, n + 1) for n in powers]):
            e = [0, 0, 0]
            for (i, _, _), degree in zip(positions, exponents):
                e[i] = degree
            w = 1 + 2 * sum(e)
            scale = Q((-1) ** sum(bool(d) for d in e), w * prod(n + 1 for n in powers))
            for i, j, k, a, b, integral in sectors:
                s = (
                    4
                    * scale
                    * arb(lengths[i]).sqrt()
                    * a ** e[j]
                    * b ** e[k]
                    * integral(e[j], e[k])
                )
                for l in range(3):
                    result[l] += (1 + (w if i == l else 0) - 2 * e[l]) * s
        return tuple(result)

    @cache
    def moment(key):
        other = set(range(3)) - {label for _, label, _ in positions}
        scale = Q(1, prod(1 + key[i] for i in other))
        result = [arb(0)] * 3
        options = []
        for _, label, first in positions:
            n = key[label]
            options.append(
                [(i, (-1) ** i * comb(n, i)) for i in range(n + 1)]
                if first
                else [(n, 1)]
            )
        for choices in product(*options):
            factor = scale * prod(c for i, c in choices)
            row = direct(tuple(i for i, c in choices))
            for i in range(3):
                result[i] += factor * row[i]
        return result

    return moment


def marked(T, label):
    @cache
    def moment(key):
        n = key[label]
        beta = Q(2, 3)
        for k in range(1, n + 1):
            beta *= Q(2 * k, 2 * k + 3)
        q = Q(2, 2 * n + 3) + beta - Q(1, n + 1)
        return (
            q
            * arb.pi()
            * arb(T).sqrt()
            / prod(key[i] + 1 for i in range(3) if i != label)
        )

    return moment


def line_integrals(c, A, center, direction, length):
    """One counterclockwise edge z=center+s*direction, 0 <= s <= length."""
    i, j = 0 if direction[0] else 1, 1 if direction[0] else 0
    delta = direction[i]
    d = A[i][i]
    s0 = delta * (center[i] + center[j] * A[i][j] / d)
    R = c - center[j] ** 2 * (A[j][j] - A[i][j] ** 2 / d)
    assert R > 0
    det = A[0][0] * A[1][1] - A[0][1] ** 2
    cross = -delta * center[1] if i == 0 else delta * center[0]
    h = cross * arb(det / (c * d)).sqrt()
    a = arb(R / c).sqrt()

    def endpoint(s):
        val = R - d * s**2
        assert val >= 0
        theta = (
            (arb(s) * arb(d).sqrt() / arb(val).sqrt()).atan()
            if val
            else (arb.pi() / 2 * (1 if s > 0 else -1))
        )
        # tan(theta/2) is well defined also at a singular corner.
        half = arb(s) * arb(d).sqrt() / (arb(R).sqrt() + arb(val).sqrt())
        angle = h * theta - 2 * (h * half / (1 + a)).atan()

        @cache
        def power(n):
            if not n:
                return (arb(s) * arb(val).sqrt() + R * theta / arb(d).sqrt()) / 2
            prev = 0 if n == 1 else (n - 1) * R * power(n - 2)
            return (prev - s ** (n - 1) * val * arb(val).sqrt()) / ((n + 2) * d)

        return angle, power

    y0, f0 = endpoint(s0)
    y1, f1 = endpoint(s0 + length)

    @cache
    def edge(p):
        shift = center[i] - delta * s0
        return center[j] ** p[j] * sum(
            comb(p[i], k) * shift ** (p[i] - k) * delta**k * (f1(k) - f0(k))
            for k in range(p[i] + 1)
        )

    return y1 - y0, (direction[1], -direction[0]), center, edge


def root_quadratic(R, labels):
    """Complete a bivariate square exactly and integrate for every monomial."""
    i, j = labels
    assert all(sum(key) <= 2 and sum(key) == key[i] + key[j] for key in R.to_dict())

    def coeff(x, y):
        return R[tuple(x if k == i else y if k == j else 0 for k in range(3))]

    A = fmpq_mat([[-coeff(2, 0), -coeff(1, 1) / 2], [-coeff(1, 1) / 2, -coeff(0, 2)]])
    assert A.det() > 0 and A[0, 0] > 0
    b = fmpq_mat([[coeff(1, 0) / 2], [coeff(0, 1) / 2]])
    H = A.inv()
    shift = H * b
    c = coeff(0, 0) + (b.transpose() * shift)[0, 0]
    area = arb(c / A.det()).sqrt()
    edges = []
    for x, y, dx, dy in [(0, 0, 1, 0), (1, 0, 0, 1), (1, 1, -1, 0), (0, 1, 0, -1)]:
        edges.append(
            line_integrals(
                c, A.tolist(), (x - shift[0, 0], y - shift[1, 0]), (dx, dy), 1
            )
        )

    def lower(p, k):
        return tuple(x - int(t == k) for t, x in enumerate(p))

    @cache
    def J(p):
        return (
            c * I(p)
            + sum((n[0] * z[0] + n[1] * z[1]) * edge(p) for _, n, z, edge in edges)
        ) / (sum(p) + 3)

    @cache
    def I(p):
        if not sum(p):
            return area * sum(v for v, *_ in edges)
        k = int(not p[0])
        t = lower(p, k)
        terms = []
        for l in range(2):
            result = t[l] * J(lower(t, l)) if t[l] else 0
            result -= sum(n[l] * edge(t) for _, n, _, edge in edges)
            terms.append(H[k, l] * result)
        return sum(terms)

    @cache
    def moment(key):
        a, b = key[i], key[j]
        return sum(
            comb(a, l)
            * comb(b, m)
            * shift[0, 0] ** (a - l)
            * shift[1, 0] ** (b - m)
            * I((l, m))
            for l in range(a + 1)
            for m in range(b + 1)
        ) / (1 + key[3 - i - j])

    return moment


def identify(reps, record):
    g = nx.Graph(record["edges"])
    for m in record["slots"]:
        a, b = g[m]
        g.remove_node(m)
        assert not g.has_edge(a, b)
        g.add_edge(a, b)
    assert len(g) == 8 and len(g.edges) == 12
    for k, rep in enumerate(reps):
        maps = GraphMatcher(g, nx.Graph(rep)).isomorphisms_iter()
        h = min((tuple(w[i] for i in sorted(g)) for w in maps), default=None)
        if h:
            return k, dict(zip(sorted(g), h))
    mapping = {u: i for i, u in enumerate(sorted(g))}
    reps.append(sorted(tuple(sorted([mapping[a], mapping[b]])) for a, b in g.edges))
    return len(reps) - 1, mapping


def paths(record, rep, mapping):
    edges = record["edges"]
    slots = record["slots"]
    g = nx.Graph(edges)
    inverse = {v: k for k, v in mapping.items()}

    def segment(a, b):
        if [a, b] in edges:
            return edges.index([a, b]), 1
        return edges.index([b, a]), -1

    chains, locations = [], {}
    for i, (a, b) in enumerate(rep):
        u, v = inverse[a], inverse[b]
        if g.has_edge(u, v):
            chains.append([segment(u, v)])
        else:
            (w,) = set(g[u]).intersection(g[v], slots)
            locations[i] = slots.index(w)
            chains.append([segment(u, w), segment(w, v)])
    assert sorted(locations.values()) == [0, 1, 2]
    assert sorted(i for r in chains for i, _ in r) == list(range(15))
    order = [r[0][0] for r in chains] + [
        chains[i][1][0] for i in sorted(locations, key=locations.get)
    ]
    columns = []
    for r in chains:
        c = {tuple(s * row[i] for row in record["cycles"]) for i, s in r}
        assert len(c) == 1
        columns.append(c.pop())
    routing = [[0, 0] for _ in edges]
    for k, m in enumerate(slots[:2]):
        path = nx.shortest_path(g, slots[2], m)
        for x, y in zip(path, path[1:]):
            i, s = segment(x, y)
            routing[i][k] = s
    begin = [[s * x for x in routing[i]] for (i, s), *_ in chains]
    for e, l in locations.items():
        i, s = chains[e][1]
        assert [s * x for x in routing[i]] == [x - y for x, y in zip(begin[e], mom[l])]
    return columns, chains, locations, begin, parity(order)


def products(C, T, H, current, labels):
    """Five signed Pfaffian minors times the current rows, in projective orientation."""

    @cache
    def det(k):
        if len(set(k)) < 5:
            return 0
        return int(fmpz_mat([C[i] for i in k]).det())

    @cache
    def omits(k, j):
        return int(
            fmpz_mat([[x for i, x in enumerate(C[e]) if i != j] for e in k]).det()
        )

    marks = sorted(labels, key=labels.get)
    # Last three columns have momenta (1,0),(0,1),(-1,-1).
    choices = [s for s in combinations(range(10), 5) if 7 in s and 8 not in s]
    slots = range(11)
    answer = [ZERO] * 5
    for four in combinations(slots, 4):
        row = [(-1) ** j * omits(four, j) for j in range(5)]
        if not any(row):
            continue
        i, j, k, l = four
        haf = H[i, j] * H[k, l] + H[i, k] * H[j, l] + H[i, l] * H[j, k]
        if not haf:
            continue
        free = [e for e in slots if e not in four]
        used = free + marks
        hol = ZERO
        for subset in choices:
            other = tuple(x for x in range(10) if x not in subset)
            coeff = (
                -parity(subset + other)
                * det(tuple(used[t] for t in subset))
                * det(tuple(used[t] for t in other))
            )
            if coeff:
                hol += coeff * prod(
                    current[e][int(t not in subset)] for t, e in enumerate(free)
                )
        val = hol * haf * parity(list(four) + free)
        for j, v in enumerate(row):
            if v:
                answer[j] += v * val
    factor = prod(T[e] for e in marks) / 4
    return [p * factor for p in answer]


def geometry(record, rep, mapping, T):
    C, chains, labels, begin, sign = paths(record, rep, mapping)
    matrix = fmpq_mat(C)
    G = (
        matrix.transpose()
        * fmpq_mat([[int(i == j) * T[i] for j in range(12)] for i in range(12)])
        * matrix
    )
    H = matrix * G.inv() * matrix.transpose()
    avg = [
        [
            ZERO + a - (mom[labels[e]][k] * X[labels[e]] if e in labels else 0)
            for k, a in enumerate(f)
        ]
        for e, f in enumerate(begin)
    ]
    current = [
        [
            avg[e][k] - sum(H[e, f] * T[f] * avg[f][k] for f in range(12))
            for k in range(2)
        ]
        for e in range(12)
    ]
    phi = products(C, T, H, current, labels)
    scale = (sign / G.det() ** 2) / arb(G.det()).sqrt()
    lengths, flows, index = {}, {}, {}
    for e, path in enumerate(chains):
        for pos, (i, s) in enumerate(path):
            index[i] = e, pos
            if e in labels:
                l = labels[e]
                lengths[i] = T[e] * (X[l] if pos else 1 - X[l])
                flows[i] = [
                    s * (x + (X[l] - pos) * y) for x, y in zip(current[e], mom[l])
                ]
            else:
                lengths[i] = T[e] * ONE
                flows[i] = [s * x for x in current[e]]
    return C, labels, phi, scale, lengths, flows, index


def row_count(record):
    term = record["terms"][0]
    return len(term["vectors"] if "vectors" in term else term["weights"])


def integrate(record, rep, mapping, T, counts):
    C, labels, phi, scale, lengths, flows, index = geometry(record, rep, mapping, T)
    slots = record["slots"]
    results = [arb(0)] * row_count(record)
    basis = [sum(x * y for x, y in zip(col, phi)) for col in zip(*record["cycles"])]
    for term in record["terms"]:
        sign = Q(1, term["signed_denominator"])
        if "pair" in term:
            pair = term["pair"]
            ids = tuple(slots.index(v) for v in pair)
            involved = [C[e] for e in labels if labels[e] in ids]
            assert fmpz_mat(involved).rank() == 2
            a, b = [int(v == pair[0]) - int(v == pair[1]) for v in slots[:2]]
            R = sum(lengths[i] * (a * p + b * q) ** 2 for i, (p, q) in flows.items())
            zeros = sum(R(*x) == 0 for x in product((0, 1), repeat=3)) // 2
            assert zeros in (0, 1)
            counts["pair", zeros] += 1
            moment = root_quadratic(R, ids)
            for k, w in enumerate(term["weights"]):
                p = (
                    sum(c * basis[i] * lengths[i] for i, c in enumerate(w) if c)
                    if any(w)
                    else ZERO
                )
                results[k] += (
                    sign
                    * sum(
                        c * moment(tuple(map(int, key)))
                        for key, c in p.to_dict().items()
                    )
                    * Q(512, 45045)
                )
        else:
            flags = term["flags"]
            i, j = [abs(k) - 1 for k in flags[:2]]
            a, b = (1 if k > 0 else -1 for k in flags[:2])

            # A=-l_b, B=l_a, P=-h_b, Q=h_a
            def weight(w):
                return (
                    a
                    * b
                    * (
                        basis[i] * bracket(w, flows[j])
                        - basis[j] * bracket(w, flows[i])
                    )
                    / 4
                )

            edges = [index[abs(f) - 1][0] for f in flags if f]
            if not flags[2]:
                assert edges[0] == edges[1] and edges[0] in labels
                counts["marked", 1] += 1
                moment = marked(T[edges[0]], labels[edges[0]])
                for k, (x, y, z) in enumerate(term["vectors"]):
                    assert weight(x) == weight(y)
                    p = weight([3 * u + v for u, v in zip(x, z)])
                    results[k] += sign * sum(
                        c * moment(tuple(map(int, key)))
                        for key, c in p.to_dict().items()
                    )
            else:
                positions = [
                    (l, labels[e], index[abs(flags[l]) - 1][1] == 0)
                    for l, e in enumerate(edges)
                    if e in labels
                ]
                assert len(set(edges)) == 3 and len(positions) <= 2
                counts["unmarked", len(positions)] += 1
                moment = unmarked([T[e] for e in edges], positions)
                for k, row in enumerate(term["vectors"]):
                    for i_w, w in enumerate(row):
                        p = weight(w)
                        results[k] += sign * sum(
                            c * moment(tuple(map(int, key)))[i_w]
                            for key, c in p.to_dict().items()
                        )
    return [scale * v for v in results]


def groups_from(path):
    stream = Path(path).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((HERE / "star.json").read_bytes())["outputs_sha256"]
    )
    records = [
        v for line in stream.splitlines() if isinstance(v := json.loads(line), dict)
    ]
    reps = []
    groups = defaultdict(list)
    for r in records:
        k, mapping = identify(reps, r)
        groups[k].append((r, mapping))
    return reps, groups


def evaluate(entries, rep, T, counts=None):
    """Scalar density in the chart with the last total fixed, for positive rational totals."""
    T = list(map(Q, T))
    assert len(T) == 12 and min(T) > 0
    if counts is None:
        counts = Counter()
    total = [arb(0)] * row_count(entries[0][0])
    for r, m in entries:
        values = integrate(r, rep, m, T, counts)
        total = [x + y for x, y in zip(total, values)]
    return total


def certified_floor(x, k):
    value = (x * 10**k).floor().unique_fmpz()
    assert value is not None
    return int(value)


def run(path):
    reps, groups = groups_from(path)
    ctx.prec = 384
    counts = Counter()
    out = []
    for k, entries in sorted(groups.items()):
        samples = []
        for i in range(3):
            T = [
                Q(
                    2
                    + (
                        (37 * j * j + 19 * i * j + 31 * k + j * 11 + i * 71 + 23) ** 3
                        % 17
                    )
                )
                for j in range(12)
            ]
            samples.append(evaluate(entries, reps[k], T, counts))
        rank = (
            3
            if any(
                any(
                    term["weights"][2]
                    if "weights" in term
                    else sum(term["vectors"][2], [])
                )
                for r, _ in entries
                for term in r["terms"]
            )
            else 2
        )
        det = arb_mat([row[:rank] for row in samples[:rank]]).det()
        assert not det.contains(0)
        out.append(
            dict(
                core=k,
                edges=reps[k],
                graphs=[r["id"] for r, m in entries],
                rank=rank,
                floors_10_35=[[certified_floor(v, 35) for v in row] for row in samples],
                determinant_floor_10_90=certified_floor(det, 90),
            )
        )
    assert sum(counts.values()) == 3 * 694 and all(n % 3 == 0 for n in counts.values())
    assert [row["rank"] for row in out] == [2, 3, 2, 3]
    return dict(
        term_counts={f"{k}_{n}": v // 3 for (k, n), v in sorted(counts.items())},
        total=sum(row["rank"] for row in out),
        cores=out,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    print(json.dumps(run(parser.parse_args().path), indent=2))
