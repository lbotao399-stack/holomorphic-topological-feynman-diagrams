"""The two-input four-loop sum with one mixed and three pure traces."""

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, product, permutations
from fractions import Fraction
from math import factorial, prod
from pathlib import Path
import json
import sys
from flint import fmpq, fmpq_mat

CORE = Path(__file__).resolve().parents[4] / "circuit-general"
sys.path[:0] = [str(CORE / "high-four/lifts"), str(CORE / "assembly")]
from chart import current_minor, point, system
from enumerate_four import parity
from integrate import normalized, sign
import periods

bare = (
    tuple(combinations(range(4), 2)),
    ((0, 1), (0, 1), (0, 2), (1, 3), (2, 3), (2, 3)),
    ((0, 0), (0, 1), (1, 2), (1, 3), (2, 3), (2, 3)),
)


def oriented(kind):
    edge = bare[kind]
    ends = sum(edge, ())
    seen = set()
    for choices in product([1, -1], repeat=4):
        cycle = []
        step = {}
        for v, k in enumerate(choices):
            d = [j for j, u in enumerate(ends) if u == v][::k]
            cycle.append(tuple(d))
            step.update(zip(d, d[1:] + d[:1]))
        remaining = set(range(12))
        faces = []
        while remaining:
            a = min(remaining)
            face = []
            while a in remaining:
                face.append(a)
                remaining.remove(a)
                a = step[a ^ 1]
            faces.append(tuple(face))
        if len(faces) != 4:
            continue
        for order in permutations(faces):
            fi = {u: i for i, f in enumerate(order) for u in f}
            keys = []
            for j in range(12):
                path = [j]
                for next_one in path:
                    for a in (next_one ^ 1, step[next_one]):
                        if a not in path:
                            path.append(a)
                keys.append(
                    tuple((path.index(a ^ 1), path.index(step[a]), fi[a]) for a in path)
                )
            key = min(keys)
            aut = keys.count(key)
            if key in seen:
                continue
            seen.add(key)
            yield cycle, order, fi, aut


def core_for(kind, idx):
    core = []
    split = []
    for i, (u, v) in enumerate(bare[kind]):
        path = [u, *[j + 4 for j, x in enumerate(idx) if x == i], v]
        split.extend([i] * (len(path) - 1))
        core.extend(zip(path, path[1:]))
    return tuple(core + [(4, 5)]), split


@cache
def bounds(core):
    tests = []
    for mask in range(1 << 6):
        n = mask.bit_count()
        if n < 2:
            continue
        idx = [
            i for i, (a, b) in enumerate(core) if (1 << a) & mask and (1 << b) & mask
        ]
        t = 4 * len(idx) - 5 * n + 6
        if t > 0:
            tests.append((idx, t))
    return sorted(tests, key=lambda z: len(z[0]))


@cache
def widthsumm(total, n):
    if not n:
        return [()] if total == 0 else []
    return [
        (a,) + t
        for a in range(max(0, total - 4 * (n - 1)), min(4, total) + 1)
        for t in widthsumm(total - a, n - 1)
    ]


@cache
def allowed_widths(kind, idx, leaf):
    core, split = core_for(kind, idx)
    tests = bounds(core)
    if any(u == v for u, v in core):
        return []
    lengths = widthsumm(11 - leaf, 8)
    out = []
    for w in lengths:
        a = w + (leaf + 1,)
        for ids, t in tests:
            if sum(a[i] for i in ids) < t:
                break
        else:
            out.append(w)
    return out


def placements(kind):
    for emb, (cycle, tours, fi, aut) in enumerate(oriented(kind)):
        assert aut == 1
        sides = {i: tuple(h for h in (0, 1) if fi[2 * i + h] == 0) for i in range(6)}
        for idx in combinations_with_replacement([i for i in range(6) if sides[i]], 2):
            core, split = core_for(kind, idx)
            for leaf in [0, 1]:
                noL = [
                    e
                    for e, i in enumerate(split)
                    if fi[2 * i] != 1 and fi[2 * i + 1] != 1
                ]
                for w in allowed_widths(kind, idx, leaf):
                    if sum(w[e] for e in noL) > 3 - leaf:
                        continue
                    shape = [[] for i in range(6)]
                    ctr = 0
                    for e, i in enumerate(split):
                        for _ in range(w[e]):
                            shape[i].append((6 + ctr, e))
                            ctr += 1
                        if core[e][1] in (4, 5):
                            shape[i].append((core[e][1], e))
                    side_options = []
                    for i, path in enumerate(shape):
                        for j, _ in path:
                            s = [h for h in (0, 1) if j > 5 or fi[2 * i + h] == 0]
                            side_options.append((j, i, s))
                    choices = sorted(side_options, key=lambda z: z[0])

                    def trial(d, faces, rem):
                        if d == len(choices):
                            yield faces
                            return
                        j, i, s = choices[d]
                        for h in s:
                            ff = fi[2 * i + h]
                            if not rem[ff]:
                                continue
                            rem[ff] -= 1
                            yield from trial(d + 1, faces + (h,), rem)
                            rem[ff] += 1

                    for side in trial(0, (), [3 - leaf, 8, 1, 1]):
                        order = [
                            [
                                (j, e)
                                for dart in tour
                                for j, e in shape[dart // 2][:: 1 - 2 * (dart % 2)]
                                if side[j - 4] == dart % 2
                            ]
                            for tour in tours
                        ]
                        # D vertices 4,5 and if no leaf X label. D0 follows X cyclically.
                        long = order[1]
                        little = order[2] + order[3]
                        for u in (
                            [4, 5] if leaf else [next(j for j, e in order[0] if j > 5)]
                        ):
                            Xe = 8 if leaf else next(e for j, e in order[0] if j == u)
                            for r in range(8):
                                points = [(None, Xe)] + long[r:] + long[:r] + little
                                axis = tuple(e for j, e in points)
                                spec = (kind, emb, idx, leaf, w, side, u, r)
                                yield spec, axis


@cache
def emb_data(k):
    return list(oriented(k))


def narrow(spec):
    k, emb, idx, leaf, w, side, u, r = spec
    cycle, tours, fi, aut = emb_data(k)[emb]
    core, split = core_for(k, idx)
    paths, edge, chains, darts = [], [], [], {}
    ctr = 6
    fullpaths = [[] for i in range(6)]
    for e, (a, b) in enumerate(core[:8]):
        path = [a, *range(ctr, ctr + w[e]), b]
        ctr += w[e]
        paths.append(path)
        i = split[e]
        long = fullpaths[i]
        long.extend(path[1:-1])
        if b in (4, 5):
            long.append(b)
        darts.setdefault(2 * i, len(edge))
        chains.append(list(range(len(edge), len(edge) + len(path) - 1)))
        edge.extend(zip(path, path[1:]))
        darts[2 * i + 1] = len(edge) - 1
    assert ctr == 17 - leaf and len(edge) == 19 - leaf
    order = [
        [
            j
            for dart in tour
            for j in fullpaths[dart // 2][:: 1 - 2 * (dart % 2)]
            if side[j - 4] == dart % 2
        ]
        for tour in tours
    ]
    long = order[1]
    outputs = [16 if leaf else u] + long[r:] + long[:r] + order[2] + order[3]
    assert sorted(outputs) == list(range(6, 17))
    if leaf:
        edge.append((u, 16))
        D = [9 - u, 16]
    else:
        t = order[0].index(u)
        D = order[0][t + 1 :] + order[0][:t]
    for j in (4, 5):
        if leaf and j == u:
            chains.append([18, len(edge)])
            edge.append((16, 17))
        else:
            chains.append([len(edge)])
            edge.append((j, 17))
    assert len(edge) == 21
    flags = [[darts[d] for d in turn] for turn in cycle]
    for j in range(4, 17 - leaf):
        inc = next(e for e in range(19 - leaf) if edge[e][1] == j)
        out = next(e for e in range(19 - leaf) if edge[e][0] == j)
        label = 18 if leaf and j == u else j + 15
        flags.append([inc, out, label] if side[j - 4] else [inc, label, out])
    if leaf:
        flags.append([18, 32, 31])
    ordered = [(j, e) for j, triple in enumerate(flags) for e in triple]
    target = (
        [(j, e) for e, pair in enumerate(edge[:19]) for j in pair]
        + [(j, j + 15) for j in outputs]
        + [(j, 32 if j == 16 else j + 15) for j in D]
    )
    assert len(set(ordered)) == 51
    chi = parity([ordered.index(a) for a in target])
    return outputs, edge, chi * (1 + leaf), chains, core


@cache
def value(core, powers):
    assert sum(powers) == 36 and max(powers) < 9
    return normalized(periods.period(core, powers, 9), powers)


@cache
def parent(core, sz):
    edge = []
    i = 6
    for (u, v), q in zip(core, sz):
        path = [u, *range(i, i + q - 1), v]
        i += q - 1
        edge.extend(zip(path, path[1:]))
    assert i == 10
    src = [[0, 0, 0] for _ in range(6)] + [
        [1, 0, 0],
        [0, 1, 0],
        [0, 0, 1],
        [-1, -1, -1],
    ]
    graph, flow = system(dict(edges=edge), src)
    f = current_minor.numerator(
        graph, src, flow, determinant=current_minor.polynomial_det
    )
    return f


def merged(spec, wave):
    outputs, edge, chi, chains, core = narrow(spec)
    src = [[0] * 5 for _ in range(18)]
    for j, q in zip(outputs, wave):
        src[j][q] = 1
        src[-1][q] -= 1
    model = system(dict(edges=edge), src)
    groups = []
    bins = []
    for path in chains:
        segments = []
        for k, e in enumerate(path):
            if not k or any(src[edge[e][0]][j] for j in (2, 3, 4)):
                segments.append(len(groups))
                groups.append([])
            groups[-1].append(e)
        bins.append(segments)
    tail = bins.pop()
    bins[-1] += tail[::-1]
    assert len(groups) == 13
    perm = [j for b in bins for j in b]
    sz = tuple(map(len, bins))
    counts = tuple(len(groups[i]) for i in perm)
    f = parent(core, sz)
    for ts in [[1 << i for i in range(21)], list(range(1, 22))]:
        q = point(model, ts)
        y = f(*[sum(ts[j] for j in groups[i]) for i in perm])
        if not q:
            assert not y
            continue
        assert abs(q) == abs(y)
        return core, sz, counts, chi * int(q // y), len(f)
    assert not f
    return core, sz, counts, 0, 0


@cache
def after(k, idx, where):
    edges, _ = core_for(k, idx)
    for mask in range(1 << 6):
        n = mask.bit_count()
        if n < 2:
            continue
        ids = [
            i for i, (a, b) in enumerate(edges) if (1 << a) & mask and (1 << b) & mask
        ]
        t = 2 * len(ids) - 3 * n + 4
        if t > sum(where.count(i) for i in ids):
            return False
    return True


@cache
def cotree(kind, idx, chains):
    if len(set(chains)) < 4:
        return False
    core, _ = core_for(kind, idx)
    reach = {0}
    for _ in range(5):
        for i, (u, v) in enumerate(core):
            if i not in chains and (u in reach or v in reach):
                reach.update((u, v))
    return len(reach) == 6


def scan(waves):
    stats = []
    tally = [Counter() for w in waves]
    hits = [[] for w in waves]
    sat = [[[i for i, c in enumerate(w) if c == q] for q in (0, 1)] for w in waves]
    for kind in range(3):
        counts = Counter()
        for spec, axis in placements(kind):
            k, emb, idx, leaf, *_ = spec
            counts[leaf] += 1
            for i, groups in enumerate(sat):
                if not all(
                    cotree(kind, idx, tuple(sorted(axis[a] for a in labels)))
                    for labels in groups
                ):
                    continue
                tally[i]["cotree"] += 1
                where = tuple(
                    sorted([8] + [e for e, q in zip(axis, waves[i]) if q >= 2])
                )
                if after(kind, idx, where):
                    tally[i]["reduced"] += 1
                    hits[i].append(spec)
        stats.append(
            dict(
                embeddings=len(emb_data(kind)), direct=counts[0], leaf_halved=counts[1]
            )
        )
    return stats, tally, hits


def moments(exact):
    bins = defaultdict(Counter)
    for (core, sz), tab in exact.items():
        if not any(tab.values()):
            continue
        terms = [(tuple(map(int, a)), int(b)) for a, b in parent(core, sz).terms()]
        for counts, sgn in tab.items():
            if not sgn:
                continue
            for a, b in terms:
                acc = 1
                p = []
                j = 0
                for length in sz:
                    total = 0
                    for _ in range(length):
                        total += counts[j] + a[j]
                        acc *= factorial(counts[j] + a[j] - 1) // factorial(
                            counts[j] - 1
                        )
                        j += 1
                    p.append(total)
                bins[core][tuple(p)] += b * sgn * acc
    return bins


def calculate(wave, counters, hits):
    exact = defaultdict(Counter)
    totals = [fmpq(0)] * 3
    for spec in hits:
        core, sz, counts, sgn, n = merged(spec, wave)
        assert n and abs(sgn) == 1 + spec[3]
        counters["monomials"] += n
        exact[core, sz][counts] += sgn
    counters["parents"] = len(exact)
    counters["signed_groups"] = sum(
        sum(bool(t) for t in tab.values()) for tab in exact.values()
    )
    parts = []
    for core, tab in moments(exact).items():
        z = [fmpq(0)] * 3
        for powers, c in tab.items():
            if c:
                for j, w in enumerate(value(core, powers)):
                    z[j] += c * w
        for j, x in enumerate(z):
            totals[j] += x
        parts.append(
            dict(
                edges=core,
                powers=sum(bool(t) for t in tab.values()),
                total=list(map(str, z)),
            )
        )
    return totals, dict(
        wave=wave,
        counts=counters,
        parts=parts,
        total=list(map(str, totals)),
        sign=sign(*(Fraction(str(x)) for x in totals)),
    )


def check():
    waves = [
        [2, 0, 0, 0, 0, 1, 1, 3, 1, 1, 4],
        [0, 0, 0, 0, 1, 1, 1, 2, 3, 1, 4],
        [0, 0, 0, 1, 1, 1, 1, 2, 3, 0, 4],
    ]
    assert all([wave.count(i) for i in range(5)] == [4, 4, 1, 1, 1] for wave in waves)
    assert (Path(periods.TABLES_OUT) / "prism_q9.json").is_file()
    shapes, tally, hits = scan(waves)
    sums, rows = zip(
        *(
            calculate(wave, counts, keep)
            for wave, counts, keep in zip(waves, tally, hits)
        )
    )
    matrix = fmpq_mat([list(v) for v in sums])
    det = matrix.det()
    assert det
    return dict(
        shapes=shapes,
        rows=rows,
        determinant=str(det),
        inverse=[list(map(str, r)) for r in matrix.inv().tolist()],
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
