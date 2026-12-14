"""Suppress the soft point on every original six-loop graph. No fresh integral evaluations."""

from collections import Counter, defaultdict
from functools import cache
from itertools import permutations, product
from argparse import ArgumentParser
from hashlib import sha256
import networkx as nx
import tempfile, subprocess
from flint import nmod_mat
from itertools import combinations
from pathlib import Path
import json, sys
from flint import fmpz_mat
from cartan import parity, bracket, mom

HERE = Path(__file__).resolve().parent
CENSUS = HERE.parent / "census"
sys.path.insert(0, str(CENSUS))
import enumerate as census


def load(name):
    return json.loads((CENSUS / (name + ".json")).read_bytes())


def maps(chains):
    A = [[0] * 10 for _ in range(10)]
    for c in chains:
        i, j = c[0], c[-1]
        A[i][j] += 1
        A[j][i] += 1
    return census.core_automorphisms(A)


def placements(chains, gr, maps, h, check=False):
    # Return all transports to one representative, including unstable path automorphisms.
    parts = [tuple(x for x in c if x != h + 10) for c in chains]
    loc = next((i, c.index(h + 10) - 1) for i, c in enumerate(chains) if h + 10 in c)

    def arrange(u):
        return tuple(
            sorted((min(u[c[0]], u[c[-1]]), max(u[c[0]], u[c[-1]]), len(c) - 2) for c in parts)
        )

    choices = [(arrange(u), u) for u in maps]
    best = min(row[0] for row in choices)
    if any(a == b and a[-1] == 0 for a, b in zip(best, best[1:])):
        return
    cuts = [0]
    for *_, b in best:
        cuts.append(cuts[-1] + b + 1)
    assert cuts[-1] == 18
    E = tuple((c[0], c[-1]) for c in chains)
    assert tuple(row[:2] for row in best) == E
    for shape, u in choices:
        if shape != best:
            continue
        # Equal nonzero parallel paths can be interchanged.
        reverse = [u[c[0]] > u[c[-1]] for c in parts]
        aligned = [c[::-1] if r else c for c, r in zip(parts, reverse)]
        inds = [
            tuple(i for i, c in enumerate(aligned) if (u[c[0]], u[c[-1]], len(c) - 2) == r)
            for r in best
        ]
        for order in product(*inds):
            if len(set(order)) < 15:
                continue
            slots = tuple(x - 10 for i in order for x in aligned[i][1:-1])
            j = order.index(loc[0])
            edge = cuts[j] + (len(aligned[loc[0]]) - 2 - loc[1] if reverse[loc[0]] else loc[1])
            sign = (
                parity(u)
                * parity(slots + (h,))
                * (-1)
                ** (sum((len(c) - 1) * d for c, d in zip(aligned, reverse)) + reverse[loc[0]])
            )
            result = (gr, tuple(row[2] for row in best)), edge, slots, sign
            if check:
                # Map each original segment to its (unoriented) target edge.
                stream = []
                for i, c in enumerate(chains):
                    j = order.index(i)
                    for a in range(len(c) - 1):
                        n = a - int(i == loc[0] and a > loc[1])
                        stream.append(cuts[j] + (len(parts[i]) - 2 - n if reverse[i] else n))
                assert sorted(stream) == sorted(list(range(18)) + [edge])
                result += (stream,)
            yield result


def vector(colors):
    t = defaultdict(lambda: [0] * 7)
    for row in colors["bare"]:
        tr = row["trace"]
        k = tr[0][2] if len(tr) == 1 else tr[0][1]
        for i, c in row["rank_coefficients"]:
            assert not t[k][i] or t[k][i] == c
            t[k][i] = c
    return [t[i] for i in range(1, 4)]


@cache
def velocities(h, slots):
    v = []
    for pair in range(2):
        block = [[0, 0] for k in range(3)]
        for w in permutations(range(4)):
            if w[h]:
                continue
            p, q = (mom[w[i] - 1] for i in slots[:2])
            target = (0, -1) if pair else (1, 0)
            s = parity(w) * bracket(p, q)
            peer = w.index(1 if pair else 2)
            k = (h + peer if h * peer == 0 else 6 - h - peer) - 1
            block[k][0] += s * bracket(target, q)
            block[k][1] += s * bracket(p, target)
        v.append(block)
    return v


def collect(omit=()):
    graphs = load("graphs_10")
    colors = load("six_loop_colors")
    actions = {}
    cores = {}
    info = defaultdict(lambda: defaultdict(Counter))
    counts = Counter()
    for g, co in zip(graphs, colors, strict=True):
        if co["graph"] in omit:
            continue
        chains, gr = g["chains"], g["core"]
        assert 16 % g["aut"] == 0
        if gr not in actions:
            cores[gr] = tuple((c[0], c[-1]) for c in chains)
            actions[gr] = maps(chains)
        color = vector(co)
        for h in range(4):
            transport = list(placements(chains, gr, actions[gr], h))
            if not transport:
                counts["parallel"] += 1
                continue
            counts["marked"] += 1
            for key, e, slots, s in transport:
                arr = info[key]
                v = velocities(h, slots)
                for d in range(7):
                    for a in range(2):
                        factor = s * sum(
                            column[d] * v[d % 2][i][a] for i, column in enumerate(color)
                        )
                        if factor:
                            assert arr["scale"][0] in (0, len(transport))
                            arr["scale"][0] = len(transport)
                            arr[e, a][d] += factor * (16 // g["aut"])
    return info, cores, counts


def frame(edges):
    tree = nx.Graph()
    tree.add_nodes_from(range(13))
    chords = []
    for j, (u, v) in enumerate(edges):
        if nx.has_path(tree, u, v):
            chords.append(j)
        else:
            tree.add_edge(u, v, idx=j)

    def route(u, v, e=None):
        path = nx.shortest_path(tree, u, v)
        a = [0] * 18
        if e is not None:
            a[e] = 1
        for x, y in zip(path, path[1:]):
            j = tree[x][y]["idx"]
            a[j] = 1 if edges[j][0] == x else -1
        return a

    rows = [route(edges[e][1], edges[e][0], e) for e in chords]
    B = [[int(i == a) - int(i == b) for a, b in edges] for i in range(12)]
    assert fmpz_mat(B) * fmpz_mat(rows).transpose() == fmpz_mat(12, 6)
    d = fmpz_mat(B + rows).det()
    assert d
    if d < 0:
        rows[0] = [-v for v in rows[0]]
    return B, rows, [route(i, 12) for i in [10, 11]]


def critical(edges):
    A = [0] * 13
    for u, v in edges:
        assert u != v and not (A[u] >> v & 1)
        A[u] += 1 << v
        A[v] += 1 << u
    for r in range(1, 6):
        for V in subsets[r]:
            if sum((A[v] & V[0]).bit_count() for v in V[1]) == 6 * r:
                yield r, V[0], sum(x >= 10 for x in V[1])


subsets = {
    r: [(sum(1 << i for i in S), S) for S in combinations(range(13), 2 * r + 1)]
    for r in range(1, 6)
}


def upper(edges, cut, row, C, f):
    # At a cut keep only interior velocity terms. With one exterior leg,
    # retain only the component transverse to that leg.
    V = cut[0][1] if cut else (1 << 13) - 1
    marked = (V >> 10).bit_count() if cut else 0
    assert marked <= 1
    groups = defaultdict(list)
    for e, c in enumerate(zip(*C)):
        u, v = edges[e]
        if not (V >> u & 1 and V >> v & 1):
            continue
        s = 1 if next(x for x in c if x) > 0 else -1
        groups[tuple(s * x for x in c)].append((e, [s * F[e] for F in f]))
    cols = []
    for group in groups.values():
        diffs = [(p[0] - group[0][1][0], p[1] - group[0][1][1]) for _, p in group[1:]]
        if len(diffs) == 2:
            assert bracket(*diffs)
            continue
        assert len(diffs) <= 1 and all(any(p) for p in diffs)
        for e, p in group:
            rows = [[row[e, a][d] for d in range(7)] for a in range(2)]
            if marked:
                vector = mom[(V >> 10).bit_length() - 1]
            elif diffs:
                vector = diffs[0]
            else:
                cols.extend(rows)
                continue
            cols.append([bracket(vector, (x, y)) for x, y in zip(*rows)])
    return cols


def modular(inp, pts=7):
    src = (HERE.parent / "color-spans/values.cpp").read_text().split("int main()")[0]
    assert src.count("F density(") == src.count("F factor=scale;") == 1
    src = src.replace("F density(", "F velocity[12];\nF density(").replace(
        "F factor=scale;", "for(int i=0;i<12;++i)hol[i][0]=velocity[i];\nF factor=scale;"
    )
    with tempfile.TemporaryDirectory() as temp:
        pp = Path(temp)
        (pp / "soft.cpp").write_text(src + (HERE / "soft_main.cpp").read_text())
        subprocess.run(
            ["g++", "-std=c++17", "-O3", "-o", str(pp / "soft"), str(pp / "soft.cpp")], check=True
        )
        ret = subprocess.run(
            [str(pp / "soft")],
            input=str(pts) + "\n" + "\n".join(inp) + "\n",
            capture_output=True,
            text=True,
            check=True,
        )
    vals = defaultdict(list)
    for l in ret.stdout.splitlines():
        j, t, *v = map(int, l.split())
        assert t == len(vals[j]) and len(v) == 7
        vals[j].append(v)
    assert all(len(rows) == pts for rows in vals.values())
    return vals, sha256(ret.stdout.encode()).hexdigest()


def run(path=None):
    info, cores, counts = collect()
    assert counts == {"marked": 4 * 4420}
    reasons = Counter()
    input_rows = []
    targets = {}
    records = {}
    for j, ((g, m), row) in enumerate(sorted(info.items())):
        chains, edges = census.expanded_graph(cores[g], [1 + k for k in m], 10)
        cut = list(critical(edges))
        if len(cut) > 1:
            reasons["multiple"] += 1
            continue
        if cut and cut[0][0] % 2 == 0:
            reasons["even"] += 1
            continue
        B, C, f = frame(edges)
        cols = upper(edges, cut, row, C, f)
        assert all(v[0] + v[1] == 0 for v in cols)
        if not any(any(v) for v in cols):
            reasons["velocity"] += 1
            continue
        rows = [[row[e, a][d] for e in range(18) for a in range(2)] for d in range(7)]
        denominator = 16 * row["scale"][0]
        assert denominator and max(abs(x) for vector in rows for x in vector) < 1000000007
        targets[j] = cols
        input_rows.append(" ".join(map(str, [j] + sum(C + f + rows, []))))
        selected = {d: rows[d] for d in range(7) if any(v[d] for v in cols)}
        records[j] = [j, g, m, denominator, selected]
    raw_lines = "".join(json.dumps(row, separators=(",", ":")) + "\n" for row in records.values())
    if path:
        Path(path).write_text(raw_lines)
    vals, digest = modular(input_rows)
    assert set(targets) == set(vals)

    def ranks(indices):
        hist = Counter()
        profile = Counter()
        for j, cols in targets.items():
            upper = fmpz_mat([[v[d] for d in indices] for v in cols]).rank()
            lower = nmod_mat([[v[d] for d in indices] for v in vals[j]], 1000000007).rank()
            assert upper == lower, (j, upper, lower)
            for d in indices:
                nz = any(v[d] for v in cols)
                assert nz == any(v[d] for v in vals[j])
                profile[d] += int(nz)
            hist[upper] += 1
        return dict(
            histogram=dict(sorted(hist.items())),
            total=sum(k * v for k, v in hist.items()),
            support=profile,
        )

    result = dict(
        original_graphs=4420,
        marked=counts["marked"],
        trivalent=len(info),
        omitted=reasons,
        remaining=len(records),
        outputs_sha256=sha256(raw_lines.encode()).hexdigest(),
        witness_sha256=digest,
        unknown=ranks((2, 4, 6)),
        all=ranks(tuple(range(7))),
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--rows")
    run(parser.parse_args().rows)
