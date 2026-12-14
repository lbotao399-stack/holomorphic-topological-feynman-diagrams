"""Paired six-loop contacts and sparse substitution using both trace types."""

from collections import Counter, defaultdict
from pathlib import Path
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import gcd, lcm
import json
import sys
from hashlib import sha256
import networkx as nx

BASE = Path(__file__).resolve().parents[1]
PAIR = BASE / "paired"
D = (0, 2, 4, 6)
LABELS = (0, 1, 2, 3)
P = ((1, 0), (-1, 0), (0, 1), (0, -1))


def read(name):
    return json.loads((BASE / (name + ".json")).read_text())


def rows(name):
    return list(map(json.loads, (PAIR / (name + ".jsonl")).read_text().splitlines()))


def sign(p):
    return (-1) ** sum(x > y for x, y in combinations(p, 2))


def mode(w):
    return w.index(w[0] ^ 1)


def slot(k):
    return (0,) + tuple(1 + (j - k) % 3 for j in range(1, 4))


def weights(tensor):
    # Matrix products E12 E23 E34 E41 and E12,E34,E21,E43.
    dst = defaultdict(Counter)
    for term in tensor:
        tours = term["trace"]
        for w in permutations(LABELS):
            pairs = ((w[i], w[j]) for t in tours for i, j in zip(t, t[1:] + t[:1]))
            if all((a + len(tours)) % 4 == b for a, b in pairs):
                for d, v in term["rank_coefficients"]:
                    dst[mode(w)][d] += sign(w) * v
    for a in dst.values():
        assert a[0] + a[1] == 0
    return dst


def transport(w, a):
    u = [0] * 4
    for j in LABELS:
        u[a[j]] = w[j]
    return mode(u)


def orbits(g):
    edges = [(a, b) for c in g["chains"] for a, b in zip(c, c[1:])]
    # Every two-edge cut is tested by direct reachability after deletion.
    cuts = set()
    net = nx.Graph(edges)
    assert net.number_of_edges() == 19
    adj = [0] * 14
    for a, b in edges:
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    for (a, b), (c, d) in combinations(edges, 2):
        adj[a] ^= 1 << b
        adj[b] ^= 1 << a
        adj[c] ^= 1 << d
        adj[d] ^= 1 << c
        seen = stack = 1 << 10
        while stack:
            u = stack & -stack
            more = adj[u.bit_length() - 1] & ~seen
            seen |= more
            stack = (stack ^ u) | more
        if (seen >> 10).bit_count() == 2:
            cuts.add((seen >> 10).bit_length() - 1)
        adj[a] ^= 1 << b
        adj[b] ^= 1 << a
        adj[c] ^= 1 << d
        adj[d] ^= 1 << c
    actions = []
    if g["aut"] == 1:
        actions = [(LABELS, 1)]
    else:
        for m in nx.algorithms.isomorphism.GraphMatcher(net, net).isomorphisms_iter():
            vm = [m[i] for i in range(14)]
            s = sign(vm) * (-1) ** sum((m[a], m[b]) not in edges for a, b in edges)
            actions.append(([v - 10 for v in vm[10:]], s))
    assert len(actions) == g["aut"]
    canon = {}
    for j in (1, 2, 3):
        out = {(transport(slot(j), perm), s) for perm, s in actions}
        if j not in cuts and (j, -1) not in out:
            canon[j] = min(out)
    return canon


def apply(src, dest, c):
    for j, v in src.items():
        if v:
            dest[j] += c * v


def merge():
    graphs = read("census/graphs_10")
    colors = read("census/six_loop_colors")
    locate = {str(g["chains"]): i for i, g in enumerate(graphs)}
    raw = {}
    ex = defaultdict(Counter)
    out = defaultdict(Counter)
    for i, (graph, color) in enumerate(zip(graphs, colors, strict=True)):
        chains = list(graph["chains"])
        ops = []
        for j, (a, b) in enumerate(zip(chains, chains[1:])):
            if len(a) == len(b) == 3 and a[::2] == b[::2]:
                chains[j : j + 2] = [a[::2], a[:2] + b[1:]]
                ops.append((a[1] - 10, b[1] - 10))
        dest = locate[str(chains)]
        for k, ws in weights(color["bare"]).items():
            w = Counter({d: Q(v, 2 * graph["aut"]) for d, v in ws.items() if v})
            raw[i, k] = w
            for mask in range(1 << len(ops)):
                p = list(slot(k))
                for j, (a, b) in enumerate(ops):
                    if mask >> j & 1:
                        p[a], p[b] = p[b], p[a]
                factor = Q((-1) ** mask.bit_count(), (-3) ** len(ops))
                apply(w, ex[dest, mode(p)], factor)
    null = 0
    for i, g in enumerate(graphs):
        if all(not ex.get((i, k)) for k in (1, 2, 3)):
            continue
        canon = orbits(g)
        for k in (1, 2, 3):
            z = ex.get((i, k), {})
            if k in canon:
                j, s = canon[k]
                apply(z, out[i, j], s)
            else:
                null += any(z.get(d) for d in D)

    def count(m):
        return sum(any(v[d] for d in D) for v in m.values())

    stats = dict(initial=count(raw), exchanged=count(ex), null=null, signed=count(out))
    return raw, out, stats


def solved():
    # Index i maps to (source order, multiplier, terms). Each term
    # acts on [01]^(6-a-b) [32]^a [02]^b in source order.
    known = {}
    for r in read("ladders/values")["graphs"]:
        known[r["graph"]] = LABELS, -Q(r["geometric_multiplier"]), [[3, 0, 1]]
    for name in ["k4/kernels", "six-core/single", "six-core/single_mixed"]:
        for i, r in read(name).items():
            known[int(i)] = LABELS, 1, r["polynomial"]
    for name in ["parallel", "cuts", "repeated"]:
        for i, r in read("links/" + name)["details"].items():
            known[int(i)] = r["source_order"], 1, r["polynomial"]
    for i in range(418, 422):
        if i == 418:
            terms = [[3, 0, *read("diamonds/scalar")["geometric_pi_3_5_7"]]]
        else:
            c = read("diamonds/right")["details"][str(i)]["polynomial"]
            terms = [[4, 0, *c[0]], [3, 0, *c[1]], [3, 1, *c[2]], [2, 1, *c[3]], [2, 2, *c[3]]]
        f = -1 if i == 418 else 1
        known[i] = LABELS, f, terms
        known[i + 4] = LABELS, -Q(2, 3) * f, terms
    assert len(known) == 179
    mixed = {int(i): r for i, r in read("six-core/two").items()}
    return known, mixed


def specialize(order, k):
    w = slot(k)

    def det(i, j):
        a, b = P[w[order[i]]]
        c, d = P[w[order[j]]]
        return a * d - b * c

    x, y, z = det(0, 1), det(3, 2), det(0, 2)
    return lambda a, b: x ** (6 - a - b) * y**a * z**b


def evaluate(ws, known, mixed):
    results = [Counter() for j in range(3)]
    for i, (order, scale, terms) in known.items():
        for k in (1, 2, 3):
            ev = specialize(order, k)
            for a, b, *coeff in terms:
                v = scale * ev(a, b)
                for j, r in enumerate(coeff):
                    if v:
                        apply(ws.get((i, k), {}), results[j], Q(r) * v)
    weights = {}
    for i, r in mixed.items():
        basis = defaultdict(Counter)
        for g in range(3):
            for k in (1, 2, 3):
                ev = specialize(LABELS, k)
                for j, (a, b) in enumerate(r["basis"]):
                    apply(ws.get((i + g, k), {}), basis[g, j], ev(a, b))
        for powers, *cols in r["rows"]:
            z = Counter()
            for g, col in enumerate(cols[:3]):
                for j, v in enumerate(col):
                    apply(basis[g, j], z, Q(v))
            weights[i, tuple(powers)] = z
    return results, weights


def stream(terms, D):
    return [[j, str(terms[j])] for j in D if terms[j]]


def check_channels(raw, out, stats):
    # Check the even-rank archive anew before applying the extra identities.
    data = read("paired/contacts")
    assert stats == data["stages"]
    known, mixed = solved()
    vals, scalars = evaluate(raw, known, mixed)
    assert (vals, scalars) == evaluate(out, known, mixed)
    for d in D:
        assert [str(row[d]) for row in vals] == data["solved_bare"][str(d)]
    even = defaultdict(list)
    for (i, p), terms in scalars.items():
        if stream(terms, D):
            even[str(i)].append([list(p), stream(terms, D)])
    assert even == data["mixed"]
    pending = {(i, k): w for (i, k), w in out.items() if i not in known and any(w.values())}
    prior = rows("pending") + data["mixed_modes"]
    assert len(prior) == len(pending) == 9722
    for i, p, terms in prior:
        assert p == list(slot(mode(p)))
        assert terms == stream(pending[i, mode(p)], D)
    assert all(w[0] + w[1] == 0 for w in list(pending.values()) + vals + list(scalars.values()))
    return vals, scalars, pending


def primitive(r):
    n = gcd(*r)
    assert n
    if next(x for x in r if x) < 0:
        n = -n
    return tuple(x // n for x in r)


def interpolation(p, q):
    # Solve for the two columns on two nonproportional input directions.
    x, y, u, v, w = p
    a, b, r, s, t = q
    d = x * b - a * y
    if d:
        return primitive(
            (
                d,
                b * u - y * r,
                x * r - a * u,
                b * v - y * s,
                x * s - a * v,
                b * w - y * t,
                x * t - a * w,
            )
        )


def strongest(points):
    # For the earliest supporting point p, each further compatible q
    # determines the same two columns. A single direction is allowed.
    pts = points.most_common()
    best = pts[0][1]
    for j, (p, n) in enumerate(pts):
        tally = Counter()
        for q, m in pts[j + 1 :]:
            cols = interpolation(p, q)
            if cols:
                tally[cols] += m
        if tally:
            best = max(best, n + max(tally.values()))
    return best


def optimize(pending):
    infinity = Counter()
    finite = Counter()
    fixed = 0
    for w in pending.values():
        r = [w[j] for j in (0, 3, 5, 2, 4, 6)]
        h = lcm(*(a.denominator for a in r))
        x, y, z, u, v, t = primitive([int(h * a) for a in r])
        if z:
            finite[x, y, z, u, v, t] += 1
        elif x or y:
            infinity[x, y, u, v, t] += 1
        else:
            fixed += 1
    # At fixed x/z the affine map depends on y/z only.
    blocks = defaultdict(Counter)
    for (x, y, z, u, v, t), n in finite.items():
        blocks[primitive((x, z))][primitive((y, z, u, v, t))] += n
    bound = sum(strongest(block) for block in blocks.values())
    delete = 745
    threshold = delete - bound
    pts = infinity.most_common()
    assert pts[0][1] < threshold
    candidates = {}
    for j, (p, n) in enumerate(pts):
        tally = Counter()
        for q, m in pts[j + 1 :]:
            cols = interpolation(p, q)
            if cols:
                tally[cols] += m
        for cols, m in tally.items():
            if m + n >= threshold:
                candidates[cols] = max(candidates.get(cols, 0), m + n)
    scores = []
    for cols, n in candidates.items():
        d, a, b, c, e, f, g = cols
        tally = Counter()
        for (x, y, z, u, v, t), m in finite.items():
            last = primitive(
                (d * z, d * u - a * x - b * y, d * v - c * x - e * y, d * t - f * x - g * y)
            )
            tally[last] += m
        last, m = tally.most_common()[0]
        scores.append([n + m, n, m, list(cols), list(last)])
    scores.sort(reverse=True)
    assert scores[0] == [delete, 720, 25, [6, 13, 6, 0, 0, 0, 0], [1, 20, 0, 0]]
    return dict(
        fixed=fixed,
        infinite=infinity.total(),
        infinite_rays=len(infinity),
        finite=finite.total(),
        finite_rays=len(finite),
        slices=len(blocks),
        slice_bound=bound,
        test_threshold=threshold,
        contenders=scores,
    )


def shifted(w):
    t = Counter(w)
    t[2] -= Q(13, 6) * w[0] + w[3] + 20 * w[5]
    return t


def reduce_table(pending):
    accepted = []
    for (i, k), w in sorted(pending.items()):
        vals = stream(shifted(w), (2, 4, 6))
        if vals:
            accepted.append([i, list(slot(k)), vals])
    assert len(accepted) == len(pending) - 745
    path = Path(__file__).with_name("smaller.jsonl")
    data = "".join(json.dumps(r, separators=(",", ":")) + "\n" for r in accepted).encode()
    if "--write" in sys.argv:
        path.write_bytes(data)
    else:
        assert data == path.read_bytes()
    return dict(
        rows=len(accepted),
        graphs=len({i for i, p, z in accepted}),
        by_rank=dict(sorted(Counter(d for i, p, z in accepted for d, v in z).items())),
        sha256=sha256(data).hexdigest(),
    )


def finite(vals):
    odd = read("paired-extra/double_lower")
    prev = read("paired/formula")
    rows = []
    for j, c in enumerate(vals):
        s = Counter()
        for d in range(7):
            h = str(d)
            if d in D:
                s[d] = Q(prev["finite"][h][j])
            else:
                s[d] = Q(odd["lower"][h][j]) + c[d]
        assert s[0] + s[1] == -Q(j == 0, 720)
        # The constant right side is c0=-1/720. Move it to the left
        # before subtracting the rank-zero equation.
        s[0] += Q(j == 0, 720)
        rows.append(s)
    return dict(
        known_pending={d: [str(-s[d]) for s in rows] for d in (0, 1, 3, 5)},
        finite={d: [str(shifted(s)[d]) for s in rows] for d in (2, 4, 6)},
    )


def run():
    vals, scalars, pending = check_channels(*merge())
    mixed = defaultdict(list)
    for (i, powers), w in sorted(scalars.items()):
        z = stream(shifted(w), (2, 4, 6))
        if z:
            mixed[i].append([powers, z])
    return dict(
        optimum=optimize(pending),
        smaller=reduce_table(pending),
        solved_bare={d: [str(row[d]) for row in vals] for d in (1, 3, 5)},
        **finite(vals),
        mixed=mixed
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
