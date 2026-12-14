"""An independent grounded cofactor and real Euler check of the 289 first currents."""

from hashlib import sha256
from importlib import import_module
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import gzip, json, sys
import networkx as nx
import numpy as np
from flint import fmpq as Q, fmpq_mat as Matrix, fmpz_mpoly_ctx

high = import_module("2026-12-13-current195")
base, path = high.base, high.path
check, digest = base.check, base.digest
original = base.DATA[289]
edges = tuple(map(tuple, original["edges"]))
bare = next(
    t
    for t in json.loads((base.BULK / "more_bare.json").read_bytes())["rows"]
    if t["index"] == 289
)
route = bare["route"]
terminal = tuple(map(tuple, route["edges"]))
order = tuple(route["target_slot"])
target = tuple(path.CORES["V7_2"])
vertices = sorted(set(sum(terminal, ())))
vertices.remove(6)
inc = base.incidence(terminal, vertices + [6])
ctx = fmpz_mpoly_ctx.get(tuple(f"r{j}" for j in range(11)))


def cofactor():
    """Polynomial grounded conductance Laplacian, using direct small determinant sums."""
    variables = ctx.gens()
    lap = [
        [
            sum(inc[e][i] * inc[e][j] * v for e, v in enumerate(variables))
            for j in range(5)
        ]
        for i in range(5)
    ]
    edge = terminal.index((6, 7))

    def determinant(omit=None):
        a, b = list(range(5)), list(range(5))
        sign = 1
        if omit is not None:
            i, j = vertices.index(omit), vertices.index(7)
            a.remove(i)
            b.remove(j)
            sign = (-1) ** (i + j)
        value = ctx.constant(0)
        for p in permutations(b):
            value += (
                sign
                * (-1) ** sum(x > y for x, y in combinations(p, 2))
                * prod(lap[i][j] for i, j in zip(a, p))
            )
        rev = {}
        for k, c in value.terms():
            powers = tuple(
                1 - int(n) - int(e == edge and omit is not None)
                for e, n in enumerate(k)
            )
            check(min(powers) >= 0 and int(c) == 1, "Multiaffine")
            rev[powers] = 1
        return ctx.from_dict(rev)

    u = determinant()
    c5, c7 = determinant(5), determinant(7)
    pieces = c5, c7 - c5, u - c7
    check(
        all(int(c) == 1 for d in pieces for _, c in d.terms())
        and len(u) == sum(map(len, pieces)) == 224,
        "Cofactors",
    )
    return pieces


def cube(r):
    """Open simplex cubature of order five on four series chains and a parallel pair."""
    solve = base.original(289)
    sample = [Q(x) for x in r]
    t = dict(zip(terminal, sample, strict=True))
    incidence = Matrix(inc)
    weighted = Matrix([[v / a for v in line] for line, a in zip(inc, sample)])
    gram = incidence.transpose() * weighted
    U = prod(sample) * gram.det()
    transfer = weighted * gram.inv()
    f, g = (transfer[terminal.index((6, 7)), vertices.index(v)] for v in (5, 7))
    rule = [(v[0], w) for v, w in path.rule(1)]
    check(all(sum(u**n * w for u, w in rule) == Q(1, n + 1) for n in range(6)), "Rule")
    direct = [Q(0)] * 4
    for ratio, w in rule:
        a, b, c = base.inverse_star(t[1, 2] / ratio, t[1, 3], t[2, 3])
        d, e, h = base.inverse_star(t[1, 2] / (1 - ratio), t[1, 7], t[2, 7])
        outer = w / (ratio * (1 - ratio))
        for nodes in product(rule, repeat=4):
            m, n, p, q = (v for v, _ in nodes)
            coeff = outer * prod(s / (v * (1 - v)) for v, s in nodes)
            orig = [
                a,
                b,
                c,
                d,
                t[1, 5],
                e,
                t[2, 6],
                t[3, 5] * m,
                t[3, 6] * n,
                h,
                t[3, 5] * (1 - m),
                t[5, 7] * p,
                t[3, 6] * (1 - n),
                t[6, 7] * q,
                t[5, 7] * (1 - p),
                t[6, 7] * (1 - q),
            ]
            D, y = solve(orig)
            check(y[15, 2] == q - (1 - p) * f - (p - q) * g, "Currents")
            for i, z in enumerate((1, p, q, y[15, 2])):
                direct[i] += coeff * D * z
    return U, direct


def forms(directory, out):
    """Compare every marked coefficient in archive order."""
    info = json.loads((directory / "info.json").read_bytes())
    check(
        info["shares"] == json.loads((directory / "shares.json").read_bytes()),
        "Metadata",
    )
    polynomials = cofactor()
    weights = ctx.constant(0)
    cubes = []
    for vec in path.POINTS:
        sample = vec[:11]
        U, ref = cube(sample)
        cubes.append((sample, U, ref))
    for j, piece in enumerate(polynomials):
        rows = json.loads((directory / f"share{j}.json").read_bytes())
        meta = info["shares"][j]
        check(len(rows) == meta["terms"] and digest(rows) == meta["sha256"], "Shares")
        den = meta["denominator"]
        poly = ctx.from_dict({tuple(p): int(v) for p, v in rows})
        check(len(poly) == len(rows), "Repeated power")
        if j == 0:
            dual = sorted(
                [[8 - a[order.index(i)] for i in range(11)], v] for a, v in rows
            )
            recovered = dict(
                target="V7_2", q=8, core_edges=target, terms=dual, denominator=den
            )
            check(digest(recovered) == bare["scalar_sha256"], "Bare comparison")
            del recovered, dual
        del rows
        for t, U, ref in cubes:
            check(Q(int(poly(*t)), den) / U**8 == ref[j], "Share integral")
        q, r = divmod(info["denominator"], den)
        check(not r, "Common denominator")
        weights += q * (poly * piece)
    for t, U, ref in cubes:
        check(
            Q(int(weights(*t)), info["denominator"]) / U**9 == ref[-1],
            "Marked integral",
        )
    check(len(weights) == info["scalar_terms"], "Term count")
    # The two terminal graphs have complementary ranks five and six.
    target_inc = base.incidence(target, list(range(7)))
    for k in combinations(range(11), 5):
        a = Matrix([inc[i] for i in k]).det()
        b = Matrix([target_inc[order[i]] for i in range(11) if i not in k]).det()
        check(a * a == b * b, "Duality")
    tests = []
    for m in range(3, 7):
        for block in combinations(range(7), m):
            selected = [int(a in block and b in block) for a, b in target]
            if sum(selected) >= m and nx.is_connected(nx.Graph(target).subgraph(block)):
                tests.append((selected, 9 * (sum(selected) + 1 - m)))
    masks = np.array([a for a, n in tests], dtype=np.int32).T
    bounds = np.array([n for a, n in tests], dtype=np.int32)

    def margin(batch):
        x = np.array(batch, dtype=np.int32)
        return min(int(x.min()), 9 - int(x.max()), int((x @ masks - bounds).min()))

    minimum = 9
    batch = []
    code = sha256()
    with gzip.open(directory / "marked.jsonl.gz", "rb") as f:
        for (key, v), line in zip(weights.terms(), f, strict=True):
            p, w = json.loads(line)
            check(
                sum(p) == 45
                and int(v) == w
                and all(int(x) + p[j] == 9 for x, j in zip(key, order)),
                "Coefficient",
            )
            batch.append(p)
            code.update(line)
            if len(batch) == 8192:
                minimum = min(minimum, margin(batch))
                batch = []
    if batch:
        minimum = min(minimum, margin(batch))
    check(minimum > 0 and code.hexdigest() == info["rows_sha256"], "Archive")
    out.update(
        cofactors=list(map(len, polynomials)),
        chart_values=[[str(t) for t in ref] for _, _, ref in cubes],
        determinants=6250,
        marked=len(weights),
        cuts=len(tests),
        minimum=minimum,
        archive_sha256=code.hexdigest(),
    )
    return info


def relations(doc):
    """Solve the incidence and oriented orbit constraints without back-substitution."""
    rows = set()
    for i in range(3):
        for v in range(12):
            a = [0] * 49
            for e, (u, w) in enumerate(edges):
                a[3 * e + i] = int(u == v) - int(w == v)
            a[-1] = int(v == 11) - int(v == 8 + i)
            rows.add(tuple(a))
    g = nx.Graph(edges)
    count = 0
    for p in nx.algorithms.isomorphism.GraphMatcher(g, g).isomorphisms_iter():
        count += 1
        check(
            prod(1 if p[a] < p[b] else -1 for a, b in edges)
            == (-1) ** sum(p[a] > p[b] for a, b in combinations(range(8), 2)),
            "Orientation",
        )
        for j, (a, b) in enumerate(edges):
            k = edges.index(tuple(sorted((p[a], p[b]))))
            for i in range(3):
                v = [0] * 49
                if p[8 + i] != 11:
                    v[3 * k + p[8 + i] - 8] += 1
                if p[11] != 11:
                    v[3 * k + p[11] - 8] -= 1
                v[3 * j + i] += 1 if p[a] > p[b] else -1
                if any(v):
                    rows.add(tuple(v))
    rank = Matrix(sorted(rows)).rank()
    check(
        (count, len(rows), rank)
        == (doc["automorphisms"], doc["equations"], doc["rank"])
        == (8, 325, 47),
        "Constraints",
    )
    for j in (48, 47):
        rows.add(tuple(int(i == j) for i in range(49)))
    check(Matrix(sorted(rows)).rank() == 49, "Missing direction")
    columns = path.COLUMNS
    vector = [x for row in doc["currents"] for x in row] + [doc["bare"]]
    check(
        vector[47] == doc["marked"]["channels"] and vector[48] == bare["channels"],
        "Data",
    )
    rows.remove(tuple(int(i == 48) for i in range(49)))
    rows.remove(tuple(int(i == 47) for i in range(49)))
    coeff = Matrix([[Q(v.get(k, 0)) for k in columns] for v in vector])
    check(Matrix(sorted(rows)) * coeff == Matrix(len(rows), len(columns)), "Currents")
    check(coeff.rank() == doc["checks"]["row_rank"], "Rank")
    signs = []
    for row in coeff.tolist()[:48]:
        lo, hi = high.enclosure(row)
        check(lo > 0 or hi < 0 or lo == hi == 0, "Sign")
        signs.append(int(lo > 0) - int(hi < 0))
    check(signs == doc["checks"]["signs"], "First currents")
    return dict(
        automorphisms=count,
        equations=len(rows),
        rank=rank,
        row_rank=coeff.rank(),
        positive=signs.count(1),
        negative=signs.count(-1),
        zero=signs.count(0),
    )


def verify(directory):
    result = {}
    info = forms(directory, result)
    print("Grounded and scalar checks complete", file=sys.stderr, flush=True)
    published = base.BULK / "current_289.json"
    doc = json.loads(
        (published if published.is_file() else directory / "receipt").read_bytes()
    )
    marked = doc["marked"]
    check(all(marked[k] == v for k, v in info.items()), "Inputs")
    result["tensor"] = relations(doc)
    plane = json.loads((directory / "plane.json").read_bytes())
    check(
        digest(sorted(plane)) == marked["plane_sha256"]
        and len(plane) == marked["plane_rows"]
        and not marked["diagonal_terms"],
        "Plane",
    )

    def rows():
        # A direct unit edge of position exponent one has gamma factor one.
        with gzip.open(directory / "marked.jsonl.gz", "rb") as f:
            for v in f:
                p, c = json.loads(v)
                yield p + [8], c

    vals = []
    for z in path.SETTINGS:
        rec = dict(terms=rows(), denominator=marked["denominator"])
        vals.append(high.angular(9, rec, plane, z))
        print("Formal point checked", file=sys.stderr, flush=True)
    result.update(
        plane_values=vals,
        plane_rows=len(plane),
        real_euler=path.euler(
            base.calibrate(), plane, dict(index=289, channels=marked["channels"])
        ),
    )
    return result


if __name__ == "__main__":
    print(json.dumps(verify(Path(sys.argv[1])), sort_keys=True, indent=1))
