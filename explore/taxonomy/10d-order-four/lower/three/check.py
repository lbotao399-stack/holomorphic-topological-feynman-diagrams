"""Complete three-letter matrix elements on three oriented colour cycles."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, product
from math import factorial, prod
from pathlib import Path
import sys
import json

from flint import fmpq, fmpq_mat, fmpz_mpoly_ctx

CORE = Path(__file__).resolve().parents[4] / "circuit-general"
sys.path[:0] = [str(CORE / "high-four/lifts"), str(CORE / "assembly")]
from chart import current_minor, point, system
from enumerate_four import parity
from integrate import normalized, sign
import periods


@cache
def skeleton(p):
    """The six internal chains followed by the three spokes."""
    A = [0, *range(2, 2 + p), 1]
    B = [0, *range(2 + p, 5), 1]
    return (
        tuple(zip(A, A[1:])) + tuple(zip(B, B[1:])) + ((0, 1), (2, 5), (3, 5), (4, 5))
    )


def loops(core, indices):
    labels = list(range(1 + max(map(max, core))))
    rank = 0
    for i in indices:
        u, v = core[i]
        a, b = labels[u], labels[v]
        if a == b:
            rank += 1
        else:
            labels = [a if t == b else t for t in labels]
    return rank


@cache
def filters(p):
    """Nonempty cyclic edge subsets after suppressing output sites."""
    out = []
    for n in range(1, 10):
        for subset in combinations(range(9), n):
            rank = loops(skeleton(p), subset)
            if rank:
                out.append(([i for i in subset if i < 6], 5 * rank + 1 - n))
    return out


def shapes():
    for p in range(4):
        for widths in product(range(5), repeat=6):
            if sum(widths) != 12:
                continue
            b = sum(widths[p + 1 : 5])
            if b > 1:
                continue
            if any(sum(widths[i] for i in g) < t for g, t in filters(p)):
                continue
            for singleton in combinations(range(widths[-1]), 1 - b):
                yield p, widths, singleton


def arrangements():
    for p, w, singleton in shapes():
        long_list = [e for e in range(p + 1) for _ in range(w[e])][::-1] + [5] * (
            w[5] - len(singleton)
        )
        short_list = [e for e in range(p + 1, 5) for _ in range(w[e])] + [5] * len(
            singleton
        )
        assert len(long_list) == 11 and len(short_list) == 1
        for r in range(11):
            yield (p, w, singleton, r), long_list[r:] + long_list[:r] + short_list


@cache
def independent(core, removed):
    """Deletion of these distinct chains must leave a connected graph."""
    if len(set(removed)) < len(removed):
        return False
    left = [i for i in range(len(core)) if i not in removed]
    return loops(core, left) == 4 - len(removed)


def allowed(wave):
    for row, labels in arrangements():
        if all(
            independent(
                skeleton(row[0]),
                tuple(sorted(e for e, c in zip(labels, wave) if c == mu)),
            )
            for mu in range(5)
        ):
            yield row


def narrow(shape, wave):
    p, w, singleton, r = shape
    core = skeleton(p)
    paths = []
    ext = {}
    ids = iter(range(5, 17))
    for i, (u, v) in enumerate(core[:6]):
        path = [u, *[next(ids) for _ in range(w[i])], v]
        paths.append(path)
        for k, j in enumerate(path[1:-1]):
            ext[j] = i > p and (i < 5 or k not in singleton)
    for d in range(2, 5):
        ext[d] = d < 2 + p
    long_list = [j for path in paths[: 1 + p] for j in path[1:-1]][::-1] + [
        j for j in paths[5][1:-1] if ext[j]
    ]
    small_list = [j for path in paths[p + 1 : 5] for j in path[1:-1]] + [
        j for j in paths[5][1:-1] if not ext[j]
    ]
    outputs = long_list[r:] + long_list[:r] + small_list
    assert len(outputs) == 12
    D = [*range(2, 2 + p), *range(4, 1 + p, -1)]
    src = [[0] * 5 for _ in range(18)]
    for j, q in zip(outputs, wave):
        src[j][q] = 1
        src[-1][q] -= 1
    edge = []
    chains = []
    for path in paths + [[j, 17] for j in range(2, 5)]:
        chains.append(list(range(len(edge), len(edge) + len(path) - 1)))
        edge.extend(zip(path, path[1:]))
    assert len(edge) == 21
    branch = [[e for e in range(18) if v in edge[e]] for v in (0, 1)]
    flags = [branch[0][k] for k in (0, 2, 1)] + branch[1]
    for j in range(2, 17):
        inc = next(e for e in range(18) if edge[e][1] == j)
        out = next(e for e in range(18) if edge[e][0] == j)
        flags.extend([inc, j + 16, out] if ext[j] else [inc, out, j + 16])
    # Colour marks at vertices 2..16 have abstract flag labels 18..32.
    ordered = [(j, e) for j in range(17) for e in flags[3 * j : 3 * j + 3]]
    target = [(j, e) for e, pair in enumerate(edge[:18]) for j in pair] + [
        (j, j + 16) for j in outputs + D
    ]
    chi = parity([ordered.index(a) for a in target])
    model = system(dict(edges=edge), src)
    return model, src, chi, chains, core


def collapsed(model, src, chains):
    """Retain one time per group after removing two saturated coordinate rows."""
    graph, flow = model
    ctx = fmpz_mpoly_ctx.get(tuple(f"x{i}" for i in range(13)))
    bins = []
    groups = []
    times = [ctx.constant(0)] * 21
    for path in chains:
        segments = []
        for k, edge in enumerate(path):
            if not k or any(flow[edge][j] != flow[path[k - 1]][j] for j in (2, 3, 4)):
                times[edge] = ctx.gen(len(groups))
                segments.append(len(groups))
                groups.append([])
            groups[-1].append(edge)
        bins.append(segments)
    assert len(groups) == 13
    f = current_minor.numerator(
        graph, src, flow, determinant=current_minor.polynomial_det, edge_times=times
    )
    for ts in [
        list(range(1, 22)),
        [(7 * i * i + 13 * i + 1) % 29 + 1 for i in range(21)],
    ]:
        assert f(*[sum(ts[i] for i in grp) for grp in groups]) == point(model, ts)
    terms = Counter()
    for mon, c in f.terms():
        assert sum(mon) == 15
        powers = tuple(sum(int(mon[i]) + len(groups[i]) for i in path) for path in bins)
        terms[powers] += int(c) * prod(
            factorial(e + len(grp) - 1) // factorial(len(grp) - 1)
            for e, grp in zip(mon, groups)
        )
    return len(f), {p: w for p, w in terms.items() if w}


@cache
def value(core, powers):
    assert sum(powers) == 36 and max(powers) < 9
    return normalized(periods.period(core, powers, 9), powers)


def calculate(wave):
    assert [wave.count(i) for i in range(5)] == [4, 4, 2, 1, 1]
    result = []
    total = [fmpq(0)] * 3
    for row in allowed(wave):
        model, src, chi, chains, core = narrow(row, wave)
        count, terms = collapsed(model, src, chains)
        v = [fmpq(0)] * 3
        for powers, c in terms.items():
            for j, w in enumerate(value(core, powers)):
                v[j] += chi * c * w
        result.append(
            dict(
                shape=row,
                chi=chi,
                monomials=count,
                merged=len(terms),
                value=list(map(str, v)),
            )
        )
        for j, x in enumerate(v):
            total[j] += 3 * x
    assert len(result) == 6 and sum(bool(x["monomials"]) for x in result) == 5
    return total, dict(
        wave=wave,
        rows=result,
        total=list(map(str, total)),
        sign=sign(*(Fraction(str(x)) for x in total)),
    )


def check():
    waves = [
        [2, 2, 0, 1, 1, 4, 3, 0, 1, 0, 0, 1],
        [1, 1, 0, 3, 1, 0, 4, 2, 2, 0, 0, 1],
        [1, 2, 1, 0, 2, 0, 0, 1, 0, 4, 3, 1],
    ]
    cases = Counter(row[0] for row in shapes())
    assert cases == {2: 53, 3: 39}
    assert (Path(periods.TABLES_OUT) / "prism_q9.json").is_file()
    values, rows = zip(*(calculate(w) for w in waves))
    matrix = fmpq_mat([list(v) for v in values])
    det = matrix.det()
    assert det == fmpq(-23333772641, 1725266865358747177379168256000000000)
    inverse = matrix.inv()
    return dict(
        shapes=cases,
        labelled=33 * sum(cases.values()),
        rows=rows,
        determinant=str(det),
        inverse=[list(map(str, r)) for r in inverse.tolist()],
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
