"""Consolidate the two root placements and isolate one square-root edge on marked triangles."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations, product
import json
from math import prod
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
from flint import fmpq as Q, fmpq_mat, nmod_mat

import core
import fractions5
import soft
import shift
import star

HERE = Path(__file__).resolve().parent
P = core.P


def get(path):
    stream = Path(path).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((HERE / "star.json").read_bytes())["outputs_sha256"]
    )
    items = [json.loads(line) for line in stream.splitlines()]
    five = [r for r in items if isinstance(r, dict)]
    family = {
        term["j"]: (
            "pair" if "pair" in term else "three" if term["flags"][2] else "marked"
        )
        for r in five
        for term in r["terms"]
    }
    assert Counter(family.values()) == {"pair": 156, "three": 389, "marked": 149}
    previous = [r for r in items if isinstance(r, list)]
    assert len(previous) == 598
    cores = {
        g["core"]: tuple((r[0], r[-1]) for r in g["chains"])
        for g in soft.load("graphs_10")
    }
    existing = {r[1] for r in previous}
    full, _, _ = soft.collect()
    remaining, _, _ = soft.collect(shift.polynomial_tables())
    extra = []
    for j, (g, m) in enumerate(sorted(full)):
        if family.get(j) not in ("pair", "three"):
            continue
        assert g in existing
        row = remaining[g, m]
        W = list(
            zip(
                *(
                    star.combine([row[e, a][d] for d in range(7)])
                    for e in range(18)
                    for a in range(2)
                )
            )
        )
        D = 16 * row["scale"][0] * star.SCALE
        assert 0 < D < P and max(abs(x) for r in W for x in r) < P
        if family[j] == "pair":
            assert sorted(m) == [0] * 13 + [1, 2]
        else:
            assert sorted(m) == [0] * 12 + [1, 1, 1]
            bare = nx.Graph([edge for edge, n in zip(cores[g], m) if not n])
            assert sum(nx.triangles(bare).values()) == 3
        extra.append([j, g, m, D, W])
    assert len(extra) == 545
    return previous, extra, five, cores


def ordered():
    idx = [a for a in product(range(7), repeat=3) if sum(a) <= 9]
    pts = [(10 + i, 1 + j, 1 + k) for i, j, k in idx]
    A = fmpq_mat([[prod(x**n for x, n in zip(v, w)) for v in pts] for w in idx])
    B = fmpq_mat(
        [[Q(18 ** (i + j + k), (j + 1) * (i + j + 2) * (k + 1))] for i, j, k in idx]
    )
    sol = A.solve(B)
    assert A * sol == B
    grid = [tuple(Q(x, 18) for x in v) + (sol[i, 0],) for i, v in enumerate(pts)]
    assert sum(p[3] for p in grid) == Q(1, 2)
    return grid


def compile_run(data):
    source = (HERE.parent / "color-spans/values.cpp").read_text().split("int main()")[0]
    source = source.replace("F density(", "F velocity[12];\nF density(").replace(
        "F factor=scale;",
        "for(int i=0;i<12;++i)hol[i][0]=velocity[i];\nF factor=scale;",
    )
    code = (HERE / "core_main.cpp").read_text()
    code = code.replace("if(mark[k]) jacobian=", "for(int h=0;h<mark[k];++h) jacobian=")
    a, b = code.index("                    if(mark[k]) {"), code.index(
        "                assert(endpoint"
    )
    code = code[:a] + """                    F last=totals[k];
                    for(int m=0;m<mark[k];++m) {
                        F value=totals[k]*sample[column++];
                        t[endpoint++]=last-value;
                        last=value;
                    }
                    t[endpoint++]=last;
                }
""" + code[b:]
    with TemporaryDirectory() as temp:
        folder = Path(temp)
        (folder / "fold.cpp").write_text(source + code)
        subprocess.run(
            [
                "g++",
                "-std=c++17",
                "-O3",
                "-o",
                str(folder / "fold"),
                str(folder / "fold.cpp"),
            ],
            check=True,
        )
        return [
            subprocess.check_output([str(folder / "fold")], input=s, text=True)
            for s in data
        ]


def evaluate(extra, cores):
    nodes = ordered()
    old, _ = core.nodes()
    grids = [old, nodes, [(z, x, y, w) for x, y, z, w in nodes]]
    data = []
    for grid in grids:
        data.append(
            [str(len(grid))]
            + [
                " ".join(
                    str(int(v.numerator) * pow(int(v.denominator), -1, P) % P)
                    for v in r
                )
                for r in grid
            ]
        )
    for j, g, m, D, W in extra:
        k = 0 if max(m) == 1 else 1 if m.index(2) < m.index(1) else 2
        _, edges = soft.census.expanded_graph(cores[g], [1 + x for x in m], 10)
        _, C, f = soft.frame(edges)
        data[k].append(
            " ".join(map(str, [g, j, D, *m] + sum(C + f + list(map(list, W)), [])))
        )
    out = compile_run(["\n".join(rows) + "\n" for rows in data])
    before = json.loads((HERE / "core.json").read_bytes())["ranks"]
    accum = {int(g): sum(record["values"], []) for g, record in before.items()}
    terms = {j: g for j, g, *_ in extra}
    for stream in out:
        for line in stream.splitlines():
            g, j, *v = map(int, line.split())
            assert len(v) == 9 and terms.pop(j) == g
            accum[g] = [(x + y) % P for x, y in zip(accum[g], v)]
    assert not terms
    final = {}
    for g, V in accum.items():
        rows = [V[i : i + 3] for i in range(0, 9, 3)]
        rank = nmod_mat(rows, P).rank()
        assert rank == before[str(g)]["rank"]
        assert rank == 3 or all(not any(W[-1]) for _, k, _, _, W in extra if k == g)
        final[g] = dict(rank=rank, rows=rows)
    return dict(
        ordered_nodes=len(nodes),
        counts=[len(v) - 1 - len(r) for r, v in zip(grids, data)],
        node_hash=sha256(
            "\n".join(",".join(map(str, z)) for z in nodes).encode()
        ).hexdigest(),
        output_hash=sha256("".join(out).encode()).hexdigest(),
        cores=final,
    )


def marked_groups(five):
    """Assign all marked terms on one core to a single length chart."""
    reps = []
    rows = defaultdict(list)
    for r in five:
        k, h = fractions5.identify(reps, r)
        rep = reps[k]
        _, chains, labels, _, _ = fractions5.paths(r, rep, h)
        pos = {i: e for e, path in enumerate(chains) for i, s in path}
        g = nx.Graph(rep)
        if k in (0, 3):
            tri = {0: (2, 3, 4), 3: (1, 6, 4)}[k]
            e, i, j = tri
            lengths = [rep.index(tuple(sorted([e, v]))) for v in (i, j)]
            lengths += [
                next(
                    n
                    for n, edge in enumerate(rep)
                    if e in edge and not set(edge) <= set(tri)
                ),
                rep.index(tuple(sorted([i, j]))),
                next(
                    n
                    for n, edge in enumerate(rep)
                    if i in edge and not set(edge) <= set(tri)
                ),
            ]
        else:
            lengths = [0, 1, 2, 3]
        group = sorted(
            (
                tuple(rep.index(tuple(sorted((w[a], w[b])))) for a, b in rep),
                tuple(w[i] for i in range(8)),
            )
            for w in GraphMatcher(g, g).isomorphisms_iter()
        )
        for term in r["terms"]:
            if "flags" not in term or term["flags"][2]:
                continue
            p, q, _ = term["flags"]
            edge = pos[abs(p) - 1]
            assert pos[abs(q) - 1] == edge and edge in labels
            special = k == 0 and set(rep[edge]) <= set(tri)
            perm, w = next(
                (perm, w)
                for perm, w in group
                if (perm[edge] == lengths[3] if special else perm[edge] not in lengths)
            )
            mapping = {v: w[b] for v, b in h.items()}
            rows[k].append((dict(r, terms=[term]), mapping, h, perm, edge, lengths))
    return reps, rows


def point(r, rep, mapping, T):
    """Rational scalar times sqrt(U)/pi at square lengths, radial convention."""
    C, labels, phi, _, _, _, index = fractions5.geometry(r, rep, mapping, T)
    _, _, _, _, sign = fractions5.paths(r, rep, mapping)
    G = fmpq_mat(C).transpose() * fmpq_mat(
        [[x * t for x in col] for col, t in zip(C, T)]
    )
    (term,) = r["terms"]
    a, b, _ = term["flags"]
    i, j = abs(a) - 1, abs(b) - 1
    edge = index[i][0]
    l = labels[edge]
    assert edge == index[j][0]
    A = [-(1 if b > 0 else -1) * row[j] for row in r["cycles"]]
    assert A == [(1 if a > 0 else -1) * row[i] for row in r["cycles"]]
    weight = sum(c * p for c, p in zip(A, phi))
    factor = (
        -sign
        * T[edge].sqrt()
        * weight
        / (4 * term["signed_denominator"] * T[-1] * G.det() ** 2)
    )

    def moment(exps):
        n = exps[l]
        return (
            Q(2, 2 * n + 3)
            + Q(2, 3) * prod(Q(2 * i, 2 * i + 3) for i in range(1, n + 1))
            - Q(1, n + 1)
        ) / prod(m + 1 for i, m in enumerate(exps) if i != l)

    integrated = sum(
        c * moment(tuple(map(int, key))) for key, c in factor.to_dict().items()
    )
    p = soft.mom[l]
    rows = []
    for x, y, z in term["vectors"]:
        assert soft.bracket(x, p) == soft.bracket(y, p)
        rows.append(integrated * soft.bracket([3 * s + t for s, t in zip(x, z)], p))
    return rows, G.det()


def marked_test(five):
    from flint import arb, ctx

    ctx.prec = 320
    reps, groups = marked_groups(five)
    result = {}
    for k, rep in enumerate(reps):
        assert nx.node_connectivity(nx.Graph(rep)) == 3
        tests = []
        counts = Counter()
        for n in range(3):
            T = [
                Q(
                    2
                    + (
                        (37 * j * j + 19 * n * j + 31 * k + 11 * j + 71 * n + 23) ** 3
                        % 17
                    )
                )
                ** 2
                for j in range(12)
            ]
            total = [Q(0)] * 3
            for r, m, h, perm, edge, lengths in groups[k]:
                values, U = point(r, rep, m, T)
                if n == 0:
                    counts[perm[edge]] += 1
                    original = [T[i] for i in perm]
                    scalar = fractions5.integrate(r, rep, h, original, Counter())
                    for x, y in zip(scalar, values):
                        assert (x * arb(U).sqrt() / (arb.pi() * original[-1])).contains(
                            y
                        )
                total = [x + y for x, y in zip(total, values)]
            tests.append([int(x.p) * pow(int(x.q), -1, P) % P for x in total])
        rank = nmod_mat(tests, P).rank()
        assert rank == 2 + int(
            any(any(sum(r["terms"][0]["vectors"][2], [])) for r, *_ in groups[k])
        )
        result[k] = dict(
            control=network(rep, lengths),
            total=len(groups[k]),
            integrate=lengths,
            marked=dict(sorted(counts.items())),
            rank=rank,
            rows=tests,
        )
    return result


def network(rep, lengths):
    """Check the affine determinant for all four lengths or the triangle formula for five."""
    from tripod import laplacian
    from four_lengths import pencil

    T = [i + 1 for i in range(12)]
    if len(lengths) == 4:
        cots = []
        for row in combinations(range(12), 5):
            if nx.is_tree(nx.Graph([e for i, e in enumerate(rep) if i not in row])):
                cots.append((sum(1 << i for i in row), prod(i + 1 for i in row)))
        assert sum(w for m, w in cots) == laplacian(rep, T, range(8))[1]
        return dict(affine=pencil(cots, lengths[:3], lengths[3]))
    a, b, e, x, y = lengths
    (apex,) = set(rep[a]) & set(rep[b])
    i = sum(rep[a]) - apex
    j = sum(rep[b]) - apex
    tri = {apex, i, j}
    assert set(rep[x]) == {i, j} and i in rep[y] and apex in rep[e]
    (z,) = [h for h, edge in enumerate(rep) if j in edge and h not in lengths]
    remaining = [k for k, edge in enumerate(rep) if not tri.intersection(edge)]
    terminals = [sum(rep[k]) - v for k, v in zip((y, z, e), (i, j, apex))]
    assert len(set(terminals)) == 3 and len(remaining) == 6
    residual = nx.Graph([rep[k] for k in remaining])
    assert len(residual) == 5 and nx.node_connectivity(residual) >= 2
    vertices = terminals[:2] + sorted(set(residual) - set(terminals)) + terminals[2:]
    M, V = laplacian([rep[k] for k in remaining], [T[k] for k in remaining], vertices)
    F = M.inv()
    C = F[0, 1]
    A0 = F[0, 0] - C
    B = F[1, 1] - C + T[z]
    assert min(A0, B, C) > 0
    for vals in product((1, 2), repeat=5):
        t = T[:]
        for k, n in zip(lengths, vals):
            t[k] = n
        A = A0 + t[y]
        d = t[x] + A + B
        r, s, l = t[a] + A * t[x] / d, t[b] + B * t[x] / d, t[e] + C + A * B / d
        assert laplacian(rep, t, range(8))[1] == V * d * (r * s + s * l + l * r)
    return dict(triangle=[apex, i, j], factors=list(map(str, (V, A0, B, C))), tests=32)


def five_extensions():
    import sympy as sp

    B, C, A, t, r = sp.symbols("B C A t r", positive=True)
    K = B + C
    g = B / sp.sqrt(K)
    H = 1 + K * t**2
    v2 = B * (1 + C * t**2)
    w2 = A + B + (K * A + B * C) * t**2
    E2 = 1 + C**2 * t**2 / K
    u = g * (1 + r**2) / (2 * r)
    h = B * (1 - r**2) / (2 * r)
    checks = [
        K * u**2 - B**2 - h**2,
        sp.diff(u, r) + h / (sp.sqrt(K) * r),
        v2 - g**2 - B * C * H / K,
        w2 - g**2 - (K * A + B * C) * H / K,
        -((B * t) ** 2) - g**2 + g**2 * H,
        -((1 + C * t**2) ** 2) - g**2 * t**2 + H * E2,
        (K * A + B * C) / (A + B) - C - A * B / (A + B),
        K - (K * A + B * C) / (A + B) - B**2 / (A + B),
        C - C**2 / K - C * B / K,
    ]
    assert all(sp.cancel(x) == 0 for x in checks)
    return len(checks)


def run(path, out):
    previous, extra, five, cores = get(path)
    six = sorted(previous + extra, key=lambda v: v[0])
    assert len(set(v[0] for v in six)) == len(six) == 1143
    for r in five:
        r["terms"] = [t for t in r["terms"] if "flags" in t and not t["flags"][2]]
        assert r["terms"]
    stream = b"".join(
        (json.dumps(item, separators=(",", ":")) + "\n").encode() for item in six + five
    )
    if out:
        Path(out).write_bytes(stream)
    s = evaluate(extra, cores)
    f = marked_test(five)
    triangles = json.loads((HERE / "five_lengths.json").read_bytes())["cores"]
    sizes = Counter(g for j, g, *_ in six)
    stats = {}
    for dim in [10, 9, 7, 6]:
        if dim > 7:
            rows = [
                (sizes[g], v["rank"])
                for g, v in s["cores"].items()
                if (str(g) in triangles) == (dim == 9)
            ]
        else:
            rows = [
                (v["total"], v["rank"])
                for v in f.values()
                if len(v["integrate"]) == 11 - dim
            ]
        stats[dim] = dict(
            cores=len(rows), terms=sum(t for t, k in rows), rank=sum(k for t, k in rows)
        )
    assert sum(v["terms"] for v in stats.values()) == 1292
    return dict(
        outputs_sha256=sha256(stream).hexdigest(),
        modulus=P,
        six=s,
        five=f,
        extension_identities=five_extensions(),
        dimensions=stats,
    )


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("path")
    parser.add_argument("--rows")
    options = parser.parse_args()
    print(json.dumps(run(options.path, options.rows), indent=2))
