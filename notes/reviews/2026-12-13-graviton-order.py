"""Exact rank and color checks for the sharp order of products of gravitons."""

from itertools import combinations, product
from collections import Counter
from fractions import Fraction as Q
from math import factorial
from json import dumps


def full_rank(rows):
    # Integral elimination, retaining exact zero tests.
    pivots = {}
    for row in rows:
        while any(row):
            i = next(i for i, v in enumerate(row) if v)
            if i not in pivots:
                pivots[i] = row
                break
            pivot = pivots[i]
            row = [a * pivot[i] - b * row[i] for a, b in zip(row, pivot)]
        else:
            return False
    return True


def supports(r):
    u = [(0, 0), (1, 0), (0, 1), (7, 3), (2, 11), (17, 19)][:r]
    slots = list(range(r))
    edges = list(combinations(slots, 2))
    rows = {}
    for a, b in edges:
        v = (u[a][1] - u[b][1], u[b][0] - u[a][0])
        rows[a, b] = [w * (int(i == a) - int(i == b)) for i in slots for w in v]
    subsets = [(set(t), 2 * k - 3) for k in range(2, r) for t in combinations(slots, k)]
    ok = cnt = 0
    for graph in combinations(edges, 2 * r - 3):
        sparse = all(
            sum(i in s and j in s for i, j in graph) <= cap for s, cap in subsets
        )
        independent = full_rank([rows[e] for e in graph])
        assert sparse == independent, (r, graph)
        ok += independent
        cnt += 1
    return dict(r=r, maximal_graphs=cnt, independent=ok)


def witness_rank(r):
    edges = [(0, 1)] + [(i, j) for i in range(2, r) for j in (0, 1)]
    # Each odd difference is a single incidence row for the axial
    # polarizations. Its cycle test is exact over the integers.
    parent = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            a = parent[a]
        return a

    count = 0
    for s, e in enumerate(edges, r):
        for i in e:
            for coord in range(3):
                if coord != min(i, 2):
                    a, b = find((i, coord)), find((s, coord))
                    assert a != b
                    parent[a] = b
                    count += 1
    assert count == 4 * (2 * r - 3) == 3 * (r + len(edges)) - r - 3
    return count


def classify(q, t, orient, mask):
    # Cyclic lists at the hubs and labelled leaves. Directed steps
    # start at the left index of the indicated matrix slot.
    hubs = [
        ["A" + str(i) for i in range(q + 1)],
        ["B" + str(i) for i in reversed(range(q + 1))],
    ]
    for h, k, label in [(0, t, "X"), (1, q - (t + 1) % (q + 1), "Y")]:
        hubs[h].insert(k + 1, label)
    ghosts = [["A0", "B0"]]
    vertices = hubs
    targets = ["X"]
    for i, v in enumerate(orient, 1):
        u, w = "u" + str(i), "v" + str(i)
        z = "Z" + str(i)
        vertices.append([u, z, w] if v else [u, w, z])
        targets.append(z)
        ghosts.append([u, "A" + str(i)])
        ghosts.append([w, "B" + str(i)])
    succ = {
        a: b for vertex in vertices for a, b in zip(vertex, vertex[1:] + vertex[:1])
    }
    graph = {s: (s, succ[s]) for s in targets + ["Y"]}
    for j, ((a, b), bit) in enumerate(zip(ghosts, mask)):
        graph[a] = (j if bit else None, succ[b])
        graph[b] = (None if bit else j, succ[a])
    order = []
    for start in targets:
        decr = []
        p = start
        while p in graph:
            v, p = graph.pop(p)
            if v is not None:
                if isinstance(v, int):
                    order.append(v)
                    v = "p"
                decr.append(v)
        if decr != ([start, "p", "Y"] if start == "X" else [start, "p", "p"]):
            return None
    assert not graph
    return (-1) ** (
        sum(mask) + sum(x > y for i, x in enumerate(order) for y in order[i + 1 :])
    ), order


def external(q):
    r = q + 2
    rank = 3 * (q + 1)
    X = (0, 1)
    Y = (2, 0)
    Z = {(3 * i, 3 * i + 1) for i in range(1, q + 1)}
    P = [(1, 2)] + [
        (a, b)
        for i in range(1, q + 1)
        for a, b in ((3 * i + 1, 3 * i + 2), (3 * i + 2, 3 * i))
    ]
    # For a hub matrix Gamma_ab, [e_ba,p] supplies the leaf contraction.
    hit = {}
    for a, b in product(range(rank), repeat=2):
        w = []
        for k, (i, j) in enumerate(P):
            if i == a:
                w.append((b, j, k, 1))
            if j == b:
                w.append((i, a, k, -1))
        if w:
            hit[a, b] = w
    # Signed pair contractions from the leaf insertion.
    links = {}
    for left, row in hit.items():
        for right, col in hit.items():
            v = Counter()
            for (i, j, k, s), (x, y, l, t) in product(row, col):
                if k == l:
                    continue
                sign = s * t * (-1 if k > l else 1)
                if j == x and (y, i) in Z:
                    v[(1 << k) | (1 << l)] += sign
                if i == y and (j, x) in Z:
                    v[(1 << k) | (1 << l)] += sign
            if any(v.values()):
                links[left, right] = [(m, c) for m, c in v.items() if c]

    def derivatives(left, right, mask):
        if not left:
            return int(mask == (1 << len(P)) - 1)
        total = 0
        for i, p in enumerate(right):
            for val, c in links.get((left[0], p), ()):
                if val & mask:
                    continue
                first, second = (j for j in range(len(P)) if val >> j & 1)
                parity = (
                    (mask >> (first + 1)).bit_count()
                    + (mask >> (second + 1)).bit_count()
                ) % 2
                total += (
                    c
                    * (-1) ** parity
                    * derivatives(left[1:], right[:i] + right[i + 1 :], mask | val)
                )
        return total

    # Expand trace(A B p) - trace(A p B) after the first contraction.
    def walk(seq):
        fixed = [seq[-1][1]] + [None] * (len(seq) - 1)
        for i, t in enumerate(seq):
            if type(t) is not tuple:
                continue
            for j, v in enumerate(t):
                pos = (i + j) % len(seq)
                if fixed[pos] != None and fixed[pos] != v:
                    return
                fixed[pos] = v
        for fill in product(range(rank), repeat=fixed.count(None)):
            it = iter(fill)
            path = [v if v != None else next(it) for v in fixed]
            terms = [[], []]
            for i, t in enumerate(seq):
                if type(t) == int:
                    terms[t].append((path[i], path[i + 1]))
            yield terms

    total = 0
    calls = 0
    for i, j, (l, p) in product(range(q + 1), range(q + 1), enumerate(P)):
        A = [0] * i + [X] + [0] * (q - i)
        B = [1] * j + [Y] + [1] * (q - j)
        for s, seq in ((1, A + B + [p]), (-1, B + A + [p])):
            for left, right in walk(seq):
                total += s * derivatives(left, right, 1 << l)
                calls += 1
    total *= r * factorial(q)
    want = r * factorial(q) ** 2 * ((-2) ** (q + 1) - 1) // 3
    assert total == want, (q, total, want)
    return dict(rank=rank, r=r, initial_monomials=calls, color_value=total)


def planar(q):
    totals = []
    for t in range(q + 1):
        count = total = 0
        for o in product(range(2), repeat=q):
            for mask in product(range(2), repeat=2 * q + 1):
                v = classify(q, t, o, mask)
                if v is not None:
                    assert o == (1,) * t + (0,) * (q - t)
                    assert mask[: 2 * t + 1] == (1,) + (0, 1) * t
                    assert all(
                        mask[2 * i - 1] == mask[2 * i] for i in range(t + 1, q + 1)
                    )
                    total += v[0]
                    count += 1
        assert count == 2 ** (q - t) and total == -((-2) ** (q - t))
        totals.append(total)
    assert 3 * sum(totals) == (-2) ** (q + 1) - 1
    return dict(q=q, faces=totals)


def coefficient(r):
    q = r - 2
    return str(Q(r * factorial(q) ** 2 * ((-2) ** (q + 1) - 1), 6 ** (q + 1)))


if __name__ == "__main__":
    print(
        dumps(
            dict(
                exterior_rank=[supports(r) for r in range(2, 7)],
                witness_rank=[witness_rank(r) for r in range(2, 41)],
                planar=[planar(i) for i in range(5)],
                matrix_derivatives=[external(i) for i in range(4)],
                coefficients=[coefficient(r) for r in range(2, 11)],
            ),
            indent=2,
            sort_keys=True,
        )
    )
