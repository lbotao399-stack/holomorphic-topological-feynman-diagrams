"""Complete order-four, four-input matrix elements with no jets."""

from itertools import product
from functools import cache
from collections import Counter
from pathlib import Path
import json
import sys
from flint import fmpq_mat

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from wheel_word import current_minor, reduce_core, wheel, prod, factorial, Q
from chart import system, point
from enumerate_four import parity
from minor import columns
from integrate import sign

core = tuple([(j, (j + 1) % 4) for j in range(4)] + [(j, 4) for j in range(4)])


def admissible(lengths, d):
    for mask in range(1 << 5):
        n = mask.bit_count()
        if n < 2:
            continue
        ids = [
            i for i, (a, b) in enumerate(core) if (1 << a) & mask and (1 << b) & mask
        ]
        if sum(d - lengths[i] for i in ids) > d * (n - 1) - 1:
            return False
    return True


def arrangements():
    for leaf in [0, 1]:
        gaps = (
            [(5, 4, 4, 4)]
            if not leaf
            else product(*[range(3, 6), range(4, 6), range(4, 6), range(3, 6)])
        )
        for w in gaps:
            if sum(w) != 17 - leaf or not admissible(w + (1 + leaf, 1, 1, 1), 5):
                continue
            path = [j for j, g in enumerate(w) for _ in range(g - 1)]
            for u in ([None] if leaf else range(13)):
                tail = path if leaf else path[:u] + path[u + 1 :]
                for r in range(12):
                    yield (leaf, w, u, r), [4 if leaf else path[u]] + tail[r:] + tail[
                        :r
                    ]


@cache
def independent(chains):
    if len(set(chains)) != len(chains):
        return False
    reach = {0}
    for _ in range(4):
        for i, (a, b) in enumerate(core):
            if i not in chains and (a in reach or b in reach):
                reach.update((a, b))
    return len(reach) == 5


def allowed(wave):
    for spec, axis in arrangements():
        if not all(
            independent(tuple(sorted(axis[i] for i, q in enumerate(wave) if q == mu)))
            for mu in range(5)
        ):
            continue
        lengths = [1] * 8
        for i, e in enumerate(axis):
            if wave[i] >= 2:
                lengths[e] += 1
        if admissible(lengths, 3):
            yield spec, axis


def narrow(spec, wave):
    leaf, w, u, r = spec
    m = 17 - leaf
    sites = [sum(w[:i]) for i in range(4)]
    pos = [j for j in range(m) if j not in sites]
    X = 16 if leaf else pos[u]
    long = [j for j in pos if j != X]
    outputs = [X] + long[r:] + long[:r]
    D = [j for j in sites if j < X][::-1] + [j for j in sites if j > X][::-1]
    if leaf:
        D[-1] = 16
    edge = [(j, (j + 1) % m) for j in range(m)]
    if leaf:
        edge.append((0, 16))
    edge.extend([(16 if leaf and j == 0 else j, 17) for j in sites])
    chains = [list(range(j, j + d)) for j, d in zip(sites, w)] + [
        ([16, 17] if leaf else [17]),
        [18],
        [19],
        [20],
    ]
    flags = []
    for j in range(m):
        inc = (j - 1) % m
        label = 16 if leaf and j == 0 else j + 17
        flags.append([inc, j, label] if j in sites or j == X else [inc, label, j])
    if leaf:
        flags.append([16, 34, 33])
    total = [(j, e) for j, f in enumerate(flags) for e in f]
    target = (
        [(j, e) for e, pair in enumerate(edge[:17]) for j in pair]
        + [(j, j + 17) for j in outputs]
        + [(j, 34 if leaf and j == 16 else j + 17) for j in D]
    )
    assert len(set(total)) == 51 and set(target) == set(total)
    chi = parity([total.index(a) for a in target])
    src = [[0] * 5 for _ in range(18)]
    for j, q in zip(outputs, wave):
        src[j][q] = 1
        src[-1][q] -= 1
    model = system(dict(edges=edge), src)
    return model, src, chains, -chi * (1 + leaf)


@cache
def parent(lengths, rows):
    assert sum(lengths) == 13 and len(rows) == 5
    edge = []
    i = 5
    for (u, v), q in zip(core, lengths):
        path = [u, *range(i, i + q - 1), v]
        i += q - 1
        edge.extend(zip(path, path[1:]))
    src = (
        [[0] * 3 for _ in range(4)]
        + [[-rows.count(c) for c in (2, 3, 4)]]
        + [[int(c == q) for c in (2, 3, 4)] for q in rows]
    )
    graph, flow = system(dict(edges=edge), src)
    return current_minor.numerator(graph, src, flow, determinant=columns)


def gather(spec, wave):
    model, src, chains, sgn = narrow(spec, wave)
    graph, flow = model
    groups = []
    sizes = []
    rows = []
    for path in chains:
        n = 0
        for k, e in enumerate(path):
            if not k or any(flow[e][j] != flow[path[k - 1]][j] for j in (2, 3, 4)):
                if k:
                    rows.append(
                        next(j for j in (2, 3, 4) if flow[e][j] != flow[path[k - 1]][j])
                    )
                groups.append([])
                n += 1
            groups[-1].append(e)
        sizes.append(n)
    f = parent(tuple(sizes), tuple(rows))
    if not f:
        return 0, (), tuple(sizes), tuple(rows)
    ts = [1 << k for k in range(21)]
    signed = point(model, ts)
    q = f(*[sum(ts[i] for i in grp) for grp in groups])
    assert signed and abs(signed) == abs(q)
    return sgn * int(signed // q), tuple(map(len, groups)), tuple(sizes), tuple(rows)


def run(wave):
    assert [wave.count(i) for i in range(5)] in [[4, 4, 2, 2, 1], [4, 4, 3, 1, 1]]
    cases = Counter()
    labels = []
    for spec, axis in allowed(wave):
        sgn, widths, sizes, rows = gather(spec, wave)
        cases[widths, sizes, rows] += sgn
        labels.append(dict(shape=spec, multiplicity=sgn))
    assert len(labels) == 5
    terms = Counter()
    for (widths, sizes, rows), sgn in cases.items():
        if not sgn:
            continue
        f = parent(sizes, rows)
        for mon, c in f.terms():
            texp = [int(b) + a for a, b in zip(widths, mon)]
            num = prod(
                factorial(q - 1) // factorial(a - 1) for q, a in zip(texp, widths)
            )
            j = 0
            powers = []
            for n in sizes:
                powers.append(sum(texp[j : j + n]))
                j += n
            terms[tuple(powers)] += sgn * int(c) * num
    hist = Counter()
    for powers, c in terms.items():
        if c:
            key, x = reduce_core(9, powers)
            hist[key] += x * c
    vals = Counter()
    for key, x in hist.items():
        if x:
            for k, w in wheel.period(9, key):
                vals[k] += w * x
    assert set(vals) <= {0, 3, 5}
    v = tuple(Q(vals[k]) for k in (0, 3, 5))
    return dict(
        wave=wave,
        survivors=labels,
        powers=sum(map(bool, terms.values())),
        histograms=sum(map(bool, hist.values())),
        coefficients=list(map(str, v)),
        sign=sign(*v),
    )


def check():
    counts = Counter(z[0] for z, axis in arrangements())
    assert counts == {0: 156, 1: 84}
    waves = [
        [0, 2, 0, 2, 4, 1, 0, 3, 0, 1, 2, 1, 1],
        [1, 2, 1, 1, 4, 3, 0, 2, 0, 0, 2, 1, 0],
        [2, 2, 1, 0, 0, 1, 1, 3, 2, 0, 0, 1, 4],
    ]
    data = [run(w) for w in waves]
    matrix = fmpq_mat([a["coefficients"] for a in data])
    assert str(matrix.det()) == "13918133/1190225926908721653350400000000000"
    return dict(
        direct=counts[0],
        leaf_halved=counts[1],
        rows=data,
        determinant=str(matrix.det()),
        inverse=[list(map(str, r)) for r in matrix.inv().tolist()],
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
