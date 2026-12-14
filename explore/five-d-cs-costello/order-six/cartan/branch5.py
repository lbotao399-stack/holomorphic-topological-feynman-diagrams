"""Forest branch tests on the two nonplanar marked five-loop cores."""

from hashlib import sha256
from math import prod
from pathlib import Path
from unittest.mock import patch
import json
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
from flint import fmpq as Q
import fold, full5, lift, periods5 as p5, signed5, soft

settings_T = {
    0: [1, 2, 3, 2, 3, 3, 1, 8, 1, 3, 11, 1],
    2: [1, 2, 3, 2, 1, 1, 1, 8, 2, 1, 11, 1],
}
here = Path(__file__).resolve().parent
pick = {0: (6, 8), 2: (5, 9)}


def groups(path, k):
    raw = Path(path).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    five = [r for line in raw.splitlines() if isinstance((r := json.loads(line)), dict)]
    reps, gr = fold.marked_groups(five)
    original = reps[k]
    forest = [0, 1, 2, *[j for j, e in enumerate(original) if 5 in e and 0 not in e]]
    tree = [original[j] for j in forest + list(pick[k])]
    assert nx.is_tree(nx.Graph(tree)) and len(nx.Graph(tree)) == 8
    g = nx.Graph(original)
    syms = sorted(
        (
            tuple(original.index(tuple(sorted((w[a], w[b])))) for a, b in original),
            tuple(w[j] for j in range(8)),
        )
        for w in GraphMatcher(g, g).isomorphisms_iter()
    )
    order = list(range(12))
    for x, y in zip((7, 10), forest[3:]):
        order[x], order[y] = order[y], order[x]
    assert [order[i] for i in (0, 1, 2, 7, 10)] == forest
    rep = [original[j] for j in order]
    out = []
    for r, _, mapping, _, e, _ in gr[k]:
        perm, w = next((p, w) for p, w in syms if p[e] not in forest)
        if perm[e] not in pick[k]:
            continue
        h = {v: w[u] for v, u in mapping.items()}
        edge = order.index(perm[e])
        (term,) = r["terms"]
        pairs, C, labels, begin, sign = p5.combos(r, rep, h)
        l = labels[edge]
        p = soft.mom[l]
        br = [
            soft.bracket([3 * s + t for s, t in zip(x, z)], p)
            for x, y, z in term["vectors"]
        ]
        assert all(
            soft.bracket(x, p) == soft.bracket(y, p) for x, y, z in term["vectors"]
        )
        weights = [Q(-sign * b, 16 * term["signed_denominator"]) for b in br]
        out.append(
            (term["j"], perm[e], weights, (r, rep, h), (pairs, C, labels, begin, l))
        )
    with patch.object(p5, "T0", settings_T[k]):
        pencils = p5.pencils(rep)
    return tree, order, pencils, out


def settings(pencils, rows):
    raw = [sum(a * b for a, b in zip(q, [1, 7, 7, 49])) for q in pencils]
    U = raw[1] + 14 * sum(raw[2:]) + 147 * raw[0]
    den = full5.size()[0]
    counts = [sum(abs(a) for a, *_ in d[0]) for *_, d in rows]
    B = den * U**5 * max(counts) * 3 * 7**3
    primes = []
    for p in lift.PRIMES:
        primes.append(p)
        if prod(primes) > 2 * B:
            break
    assert prod(primes) > 2 * B
    return U, counts, den, B, primes


def streams(path, folder, k):
    tree, order, pencils, rows = groups(path, k)
    U, counts, den, B, primes = settings(pencils, rows)
    data = []
    digests = []
    for p in primes:
        target = folder / f"branch5-{k}-{p}"
        if not target.exists():
            with patch.object(p5, "T0", settings_T[k]):
                full5.stream(rows, p, target, pencils)
        raw = target.read_bytes()
        digests.append(sha256(raw).hexdigest())
        data.append([tuple(map(int, line.split())) for line in raw.splitlines()])
        assert len(data[-1]) == 12691 and all(len(z) == len(rows) for z in data[-1])
    with patch.object(lift, "PRIMES", primes):
        values = [
            lift.crt([[z[i] for z in col] for col in data], den, B)
            for i in range(len(rows))
        ]
    return (
        rows,
        values,
        dict(
            tree=tree,
            edge_permutation=order,
            pencils=pencils,
            lengths=settings_T[k],
            U=U,
            counts=counts,
            den=den,
            height=B,
            primes=primes,
            digests=digests,
        ),
    )


def configure(P):
    a, b, c, d = P[2]
    u, v = Q(b, d), Q(c, d)
    ps = [
        a + b * signed5.y + c * signed5.x + d * signed5.x * signed5.y
        for a, b, c, d in P
    ]
    ps.extend([sum(ps[2:]) - z for z in ps[2:]])
    return patch.multiple(
        signed5, pencils=P, pens=ps, scale_u=u, scale_v=v, radius=Q(1, 10)
    )


def prepare(path, folder, k):
    rows, v, info = streams(path, folder, k)
    keys = [(s, i) for s in pick[k] for i in (0, 1)]
    singleton = next(s for s in pick[k] if sum(e == s for j, e, *_ in rows) == 1)
    j, e, w, *_ = next(row for row in rows if row[1] == singleton)
    assert w[0] and w[1]
    keys.remove((singleton, 1))
    info.update(
        keys=keys,
        singleton=singleton,
        weights=[[j, e, *map(str, w)] for j, e, w, *_ in rows],
    )
    P = info["pencils"]
    sums = {}
    info["moments"] = []
    with configure(P):
        for s, i in keys:
            vals = [
                sum(z * wt[i] for z, (j, e, wt, *_) in zip(sample, rows) if e == s)
                for sample in zip(*v)
            ]
            result = full5.reductions(vals)
            raw = json.dumps(full5.pack(result))
            (folder / f"branch5-{k}-{s}-{i}.json").write_text(raw)
            sums[s, i] = result
            info["moments"].append(
                dict(
                    sha256=sha256(raw.encode()).hexdigest(),
                    terms=[len(p) for d, p in result],
                )
            )
    return info, sums


def interval(v, scale):
    from flint import arb

    i = int((v * scale).lower().floor().unique_fmpz())
    assert v > arb(Q(i, scale)) and v < arb(Q(i + 1, scale))
    return [i, i + 1]


def values(info, sums, k):
    from flint import arb, ctx

    ctx.prec = 384
    keys = list(sums)
    assert [list(c) for c in keys] == [list(c) for c in info["keys"]]
    bound = 10**40
    parts = 15
    order = 79
    scale = 10**24
    with configure(info["pencils"]):
        a = 1 / (2 * parts * signed5.radius)
        error = 8 * bound * a ** (2 * order) / (1 - a)
        assert error < Q(1, 10**30)
        pts = signed5.nodes(parts, order)
        assert all(w > 0 for _, w in pts)
        totals = [arb(0) for _ in keys]
        sectors = []
        for e in (0, 1):
            grid, pars, mag = full5.compact_system(sums, e, keys, bound, Q(15, 2))
            sectors.append(dict(powers=pars, bounds=mag))
            out = full5.integrate(grid, pars, pts, keys)
            totals = [u + v for u, v in zip(totals, out)]
        cols = {c: (v + arb(0, arb(error))) * arb.pi() for c, v in zip(keys, totals)}
        s = info["singleton"]
        row = next(row for row in info["weights"] if row[1] == s)
        ratio = Q(row[3]) / Q(row[2])
        cols[s, 1] = cols[s, 0] * ratio
        a, b = pick[k]
        det = cols[a, 0] * cols[b, 1] - cols[a, 1] * cols[b, 0]
        assert not det.contains(0)
        m = [[interval(cols[s, i], scale) for i in (0, 1)] for s in pick[k]]
        info.update(
            parts=parts,
            order=order,
            error=str(error),
            sectors=sectors,
            scale=scale,
            values=m,
            determinant_sign=1 if det > 0 else -1,
        )
        return info


def main(path, folder, k):
    info, sums = prepare(path, folder, k)
    return values(info, sums, k)


if __name__ == "__main__":
    from argparse import ArgumentParser
    from tempfile import TemporaryDirectory

    p = ArgumentParser()
    p.add_argument("path")
    p.add_argument("--cache", type=Path)
    p.add_argument("--core", type=int, choices=[0, 2])
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        folder = args.cache or Path(tmp)
        folder.mkdir(parents=True, exist_ok=True)
        cores = list(pick) if args.core is None else [args.core]
        print(json.dumps({k: main(args.path, folder, k) for k in cores}, indent=2))
