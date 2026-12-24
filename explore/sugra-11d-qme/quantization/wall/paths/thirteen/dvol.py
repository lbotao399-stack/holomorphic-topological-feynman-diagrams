"""Spin circuits in the four-loop Jacobi correction and active label counts."""

from collections import Counter
from itertools import combinations, product


def cores(degrees, spin):
    # Parallel edges of the same species have no order at this stage.
    pairs = list(combinations(range(len(degrees)), 2))
    skew = [n - a for n, a in zip(degrees, spin, strict=True)]
    spin = list(spin)
    graph = []
    vertices = set(range(len(degrees)))

    def good():
        # Connected after deleting any vertex. Components separated at a
        # ground point have independent time dilations.
        for x in vertices:
            active = vertices - {x}
            reached = {min(active)}
            while True:
                more = {
                    a if b in reached else b
                    for a, b, _ in graph
                    if x != a and x != b and (a in reached or b in reached)
                } - reached
                if not more:
                    break
                reached |= more
            if reached != active:
                return False
        return True

    def build(i):
        if i == len(pairs):
            if not any(spin + skew) and good():
                yield tuple(graph)
            return
        a, b = pairs[i]
        for s in range(min(spin[a], spin[b]) + 1):
            for k in range(min(skew[a], skew[b]) + 1):
                spin[a] -= s
                spin[b] -= s
                skew[a] -= k
                skew[b] -= k
                n = len(graph)
                graph.extend([(a, b, 1)] * s + [(a, b, 0)] * k)
                if (
                    i + 1 == len(pairs)
                    or pairs[i + 1][0] == a
                    or not (spin[a] + skew[a])
                ):
                    yield from build(i + 1)
                del graph[n:]
                spin[a] += s
                spin[b] += s
                skew[a] += k
                skew[b] += k

    yield from build(0)


def paths(graph, ends):
    # Paths on the internal spin graph with the special vertices split.
    edges = [(a, b) for a, b, s in graph if s]
    answer = []
    while edges:
        for i, (a, b) in enumerate(edges):
            if a in ends or b in ends:
                break
        else:
            i = 0
        a, b = edges.pop(i)
        if b in ends:
            a, b = b, a
        start = a
        interior = []
        while b not in ends and b != start:
            interior.append(b)
            i = next(i for i, edge in enumerate(edges) if b in edge)
            u, v = edges.pop(i)
            b = u if b == v else v
        answer.append((min(start, b), max(start, b), len(interior)))
    return tuple(sorted(answer))


def jacobi():
    # 0 = C6. 1 = opposite Jacobi. Remaining vertices are ordinary cubics.
    for k in (4, 5):
        n = 6 - k
        patterns = Counter()
        for sp in product((0, 2), repeat=n):
            for g in cores((k, 4) + (3,) * n, (4, 4) + sp):
                p = paths(g, {0, 1})
                patterns[p] += 1
                if k == 5:
                    assert p.count((0, 1, 0)) == 3
                    assert (0, 1, 1) in p
        print("Jacobi at mark valence", k, "labelled cores", sum(patterns.values()))
        for p in sorted(patterns):
            print(" endpoints and ordinary spin vertices", p)


def third():
    # 0 = C6. 1 and 2 = ordinary cubics. 3 = one new external spinor.
    all_patterns = Counter()
    for x, y in product((0, 2), repeat=2):
        for g in cores((4, 3, 3, 2), (3, x, y, 1)):
            p = paths(g, {0, 3})
            all_patterns[p] += 1
            if (0, 0, 2) in p:
                assert (0, 3, 0) in p
                assert g.count((1, 2, 1)) == 1
                assert g.count((0, 1, 1)) == g.count((0, 2, 1)) == 1
    print("third, one extra skew cut", sorted(all_patterns.items()))
    assert all_patterns[((0, 0, 2), (0, 3, 0))] == 2


def second():
    # 0 = J2(6). 1 = ordinary cubic. 2 and 3 = new external spinors.
    patterns = Counter()
    for x in (0, 2):
        for g in cores((3, 3, 2, 2), (2, x, 1, 1)):
            p = paths(g, {0, 2, 3})
            patterns[p] += 1
            if (0, 0, 1) in p:
                assert g.count((0, 1, 1)) == 2
                assert g.count((2, 3, 1)) == 1
    print("second, one extra skew cut", sorted(patterns.items()))
    assert patterns[((0, 0, 1), (2, 3, 0))] == 2


def labels():
    for case, old, new, end in (
        ("fourth on the uncut pair", 2, 13, 0),
        ("fourth after the gauge action", 2, 14, 0),
        ("Jacobi", 2, 14, 0),
        ("D1", 2, 12 + 2, 0),
        ("third on the crossed pole", 2 + 3, 11, 0),
        ("third spin output", 2, 9, 5),
        ("second spin output", 6, 5, 5),
        ("second pure on Vct", 9, 7, 0),
    ):
        q = old + new + end
        assert q <= 16
        print(case, "independent labels", q)
        if "spin output" in case or "on Vct" in case:
            assert q + 2 == 18
            print(" with one extra independent skew cut", q + 2)


if __name__ == "__main__":
    jacobi()
    third()
    second()
    labels()
