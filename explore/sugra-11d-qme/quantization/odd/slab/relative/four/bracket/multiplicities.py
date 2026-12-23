"""Ranks on the scalar momentum factors at fixed total marked excess."""

from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path

here = Path(__file__).resolve().parent
# All direct high-excess tests are at or above the cut.
cut = {(1, 1): 5, (1, 2): 7, (2, 0): 5, (2, 1): 7, (2, 2): 8}
coupled = {(1, 1, (2,), (2,)), (2, 1, (2,), (2, 2))}


def decode(text):
    return tuple(int(c, 16) for c in text if c != "-")


@cache
def strips(shape, degree):
    """Pieri rule for one symmetric power, in interlacing form."""
    tails = [range(lo, hi + 1) for hi, lo in zip(shape, shape[1:] + (0,))]
    result = []
    for row in product(*tails):
        first = sum(shape) + degree - sum(row)
        if not shape or first >= shape[0]:
            result.append(tuple(x for x in (first, *row) if x))
    return result


def terms(excess):
    """Symmetric powers in one list, exterior square for coincident orders."""
    orders = tuple(i + 1 for i in excess)
    if len(orders) != 2 or orders[0] != orders[1]:
        yield orders, 1
        return
    d = orders[0]
    for j in range(1, d + 1, 2):
        yield (2 * d - j, j), 1
        yield (2 * d - j + 1, j - 1), -1


@cache
def multiplicity(z, y):
    result = Counter()
    for (u, a), (v, b) in product(terms(z), terms(y)):
        current = Counter({(): a * b})
        for degree in u + v:
            nxt = Counter()
            for shape, n in current.items():
                for larger in strips(shape, degree):
                    nxt[larger] += n
            current = nxt
        result.update(current)
    assert all(n >= 0 for n in result.values())
    return +result


def audit():
    counts = Counter()
    by_source = Counter()
    groups = defaultdict(set)
    for line in (here.parent / "secondary").read_text().splitlines():
        r, s, h, x, z, y, n = line.split()
        rs = int(r), int(s)
        if rs not in cut or h == "7":
            continue
        z, y = decode(z), decode(y)
        w = sum(z + y)
        if w >= cut[rs]:
            continue
        key = (*rs, w)
        groups[key].add((z, y))
        counts[(*key, int(h), x)] += int(n)
    for key, profiles in groups.items():
        for z, y in profiles:
            m = multiplicity(z, y)
            for p, v in m.items():
                by_source[(*key, p)] += v

    sizes = Counter()
    total = Counter()
    trials = set()
    for row in (here / "shapes").read_text().splitlines():
        r, s, h, x, text, m, n = row.split()
        p = decode(text)
        r, s, h, m, n = map(int, (r, s, h, m, n))
        w = sum(p) - r - s
        key = r, s, w, p
        assert m == by_source[key] > 0
        if h < 8:
            continue
        assert (key, h, x) not in trials
        trials.add((key, h, x))
        assert sum(decode(x)) + w == 14
        sizes[(r, s, w, h, x)] += m * n
        if h == 8:
            total[key] += n
    assert counts == sizes

    full = by_source.copy()
    for r, s, z, y in coupled:
        assert (z, y) in groups[r, s, sum(z + y)]
        for p, v in multiplicity(z, y).items():
            by_source[r, s, sum(z + y), p] -= v
    used = set()
    ranks = Counter()
    for line in (here / "schur.log").read_text().splitlines():
        r, s, w, text, m, columns, probes, rank = line.split()
        r, s, w, m, columns, probes, rank = map(
            int, (r, s, w, m, columns, probes, rank)
        )
        key = r, s, w, decode(text)
        assert full[key] == m and m > 0
        assert 0 <= by_source[key] <= m
        assert 0 <= rank <= columns <= total[key] and rank <= probes
        assert key not in used
        used.add(key)
        ranks[r, s] += by_source[key] * rank
    assert used == set(total), sorted(set(total) - used)
    return ranks


if __name__ == "__main__":
    for (r, s), value in sorted(audit().items()):
        print(r, s, value)
