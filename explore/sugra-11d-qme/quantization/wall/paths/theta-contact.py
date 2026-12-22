"""Incidence, Wick and transport checks for the two-loop contact."""

from fractions import Fraction as F
from itertools import pairwise, product


def det(m):
    a = [list(map(F, t)) for t in m]
    d = 1
    for i, row in enumerate(a):
        j = next((j for j in range(i, len(a)) if a[j][i]), None)
        if j is None:
            return 0
        if j > i:
            a[i], a[j] = a[j], a[i]
            d = -d
        row = a[i]
        d *= row[i]
        for j in range(i + 1, len(a)):
            if a[j][i]:
                c = a[j][i] / row[i]
                for k in range(i, len(row)):
                    a[j][k] -= c * row[k]
    return d


def signs(shape):
    edges = []
    arms = []
    first = 1
    for n in shape:
        path = [0, *range(first, first + n - 1), 9]
        edges.extend(pairwise(path))
        arms.append(range(len(edges) - n, len(edges)))
        first += n - 1
    rows = [[(a == i) - (b == i) for a, b in edges] for i in range(9)]
    for i in range(2):
        rows.append([(e in arms[i]) - (e in arms[i + 1]) for e in range(11)])
    p, q, r = shape
    assert det(rows) == (-1) ** (q - 1) * (p * q + q * r + r * p)
    flags = [(e, v) for e, ab in enumerate(edges) for v in ab]
    order = [(-1, v) for v in range(1, 9)] + flags
    local = [x for v in range(10) for x in order if x[1] == v]
    perm = list(map(order.index, local))
    assert sum(y < x for i, x in enumerate(perm) for y in perm[i + 1 :]) % 2
    # One momentum component; solve the conservation equations explicitly.
    times = [F(2 * e + 1, 31) for e in range(11)]
    mom = [0] + [(-1) ** j * (2 * j + 1) for j in range(8)]
    totals = [sum(times[e] for e in arm) for arm in arms]
    sigma = {
        edges[e][0]: sum(times[e : arm.stop]) / totals[i]
        for i, arm in enumerate(arms)
        for e in arm[1:]
    }
    shared = sum(x * mom[v] for v, x in sigma.items())
    volt = shared / sum(1 / t for t in totals)
    y = []
    for i, arm in enumerate(arms):
        labels = [edges[e][0] for e in arm[1:]]
        x = volt / totals[i] - sum(sigma[j] * mom[j] for j in labels)
        y.append(x)
        for j in labels:
            assert x == volt / totals[i] + sum(
                ((sigma[k] > sigma[j]) - sigma[k]) * mom[k] for k in labels
            )
            x += mom[j]
            y.append(x)
        assert sum(times[e] * y[e] for e in arm) == volt
    assert all(sum(c * x for c, x in zip(row, y)) == m for row, m in zip(rows, mom))


def attachments(t):
    # 0,...,t-1 are transports, all other labels are gauge actions.
    # -1 means the shared-current term.
    cases = 0
    for arrows in product(range(-1, 8), repeat=t):
        components = [{i} for i in range(8)]
        for i, j in enumerate(arrows):
            if j < 0:
                continue
            merged = components[i] | components[j]
            for k in merged:
                components[k] = merged
        for block in set(map(frozenset, components)):
            if max(block) >= t:
                assert sum(k >= t for k in block) == 1
                assert all(arrows[k] != -1 for k in block if k < t)
        cases += 1
    return cases


def count():
    # Sourced fourth-trace and free path representatives. The two
    # gauge-closed currents have lengths two and four.
    pure = []
    paths = []
    for h, s, r in product(range(8), range(10), range(1, 6)):
        if h + 2 * s + 4 * r != 20:
            continue
        if not h or (h, r) in [(2, 1), (2, 2), (4, 1)]:
            continue
        assert s + r <= 6
        pure.append((h, s, r))
    for h, s, r, b, c in product(range(8), range(10), range(5), range(7), range(2)):
        n = b + c
        if n % 2 == 0 or 2 + h + 2 * s + 4 * r + 3 * b + 5 * c != 20:
            continue
        if h + s + r < 5 and s + r + n < 8:
            continue
        if (h, b, c, r) in [
            (1, 1, 0, 0),
            (3, 1, 0, 0),
            (1, 0, 1, 0),
            (3, 0, 1, 0),
            (1, 3, 0, 0),
            (3, 3, 0, 0),
            (3, 2, 1, 0),
            (1, 1, 0, 1),
        ]:
            continue
        assert n in (1, 3)
        if n == 3:
            assert s <= 2 and (r or not c or s <= 1)
            if not r:
                assert s + (n - 1 + 8 + (4 if c else 2)) // 2 <= 8
            if r == 1:
                assert s + (n + 8 + 1) // 2 <= 8
        if n == 1:
            assert s <= 5 and (not r or s <= 4)
        paths.append((h, s, r, b, c))
    print("pure (h,s,r)", pure)
    print("marks (h,s,r,b,c)", paths)
    print(
        "possible nine-cycle same-factor cuts",
        [x for x in pure if x[1] + 4 >= 9],
        [x for x in paths if x[1] + 4 >= 9],
    )


shapes = [(p, q, 11 - p - q) for p in range(1, 10) for q in range(1, 11 - p)]
for shape in shapes:
    signs(shape)
print(
    "ordered shapes",
    len(shapes),
    "nonzero-length candidates",
    sorted({tuple(sorted(t)) for t in shapes if max(t) <= 5}),
)
print("transport attachment tests", [attachments(t) for t in range(5)])
count()
