"""Two ordered heat faces with one exterior strand between spin circuits."""

from collections import Counter, defaultdict
from itertools import combinations


def match(items):
    if not items:
        yield ()
        return
    x = items[0]
    for i, y in enumerate(items[1:], 1):
        for tail in match(items[1:i] + items[i + 1 :]):
            yield ((x, y), *tail)


def circuits(matching):
    adjacent = {}
    for x, y in matching:
        adjacent[x], adjacent[y] = y, x
    result = []
    while adjacent:
        a = next(iter(adjacent))
        interval = []
        while a in adjacent:
            v, _ = a
            b = adjacent.pop(a)
            del adjacent[b]
            interval.append(v)
            a = (b[0], b[1] ^ 1)
        result.append(tuple(sorted(interval)))
    return tuple(sorted(result))


def connected(edges):
    graph = defaultdict(set)
    for i, j, _ in edges:
        graph[i].add(j)
        graph[j].add(i)
    seen = {min(graph)}
    for _ in graph:
        seen |= {j for i in seen for j in graph[i]}
    return len(seen) == len(graph)


def loops(edges):
    return len(edges) + 1 - len({x for i, j, _ in edges for x in (i, j)})


def good(edges):
    # One connected positive-loop operation, suppressing bivalent sites.
    if len(edges) == 1:
        return edges[0][0] == edges[0][1]
    degrees = Counter(z for a, b, _ in edges for z in (a, b))
    if min(degrees.values()) < 2 or any(a == b for a, b, _ in edges):
        return False
    for x in degrees:
        test = set(degrees) - {x}
        seen = {min(test)}
        for _ in test:
            seen |= {
                u
                for a, b, _ in edges
                for u, v in ((a, b), (b, a))
                if u in test and v in seen
            }
        if seen != test:
            return False
    return connected(edges) and max(degrees.values()) <= loops(edges) + 1


def decompositions(edges):
    # All arms in one positive-loop operation, including external
    # bracket or a tree on a subdivision site.
    if good(edges):
        yield set(range(len(edges))), set(), "single"
    for n in range(1, len(edges)):
        for inner in combinations(range(len(edges)), n):
            selected = [edges[i] for i in inner]
            if not good(selected) and not (n == 1 and selected[0][0] != selected[0][1]):
                continue
            old = {z for a, b, _ in selected for z in (a, b)}
            outside = set(range(len(edges))) - set(inner)
            rest = [
                (-1 if a in old else a, -1 if b in old else b, t)
                for i, (a, b, t) in enumerate(edges)
                if i in outside
            ]
            if good(rest):
                kind = "derivative" if 0 in old else "Hessian"
                if loops(selected) == 0:
                    kind += " tree"
                yield set(inner), outside, kind


def count(m):
    flags = 2 * m - 4
    seen = set()
    histogram = Counter()
    remain = set()
    # The remaining cubic is hSS, hWW (connected or closed W) or hhh.
    for kind in ("hSS", "hWW", "Wloop", "hhh"):
        multiplicities = (flags, 2, 2, 2 if kind == "hSS" else 0)
        slots = [(v, k) for v, n in enumerate(multiplicities) for k in range(n)]
        for pair in match(slots):
            paths = circuits(pair)
            if any(1 in p and 2 in p for p in paths):
                continue
            edges = sorted((min(a[0], b[0]), max(a[0], b[0]), "S") for a, b in pair)
            edges += [(0, 3, "h")]
            if kind == "hWW":
                edges += [(1, 3, "W"), (2, 3, "W")]
            else:
                edges += [(1, 2, "W")]
            if kind == "Wloop":
                edges += [(3, 3, "W")]
            if kind == "hhh":
                edges += [(3, 3, "h")]
            key = (paths, tuple(edges))
            if key in seen or not connected(edges):
                continue
            assert loops(edges) == m
            seen.add(key)
            for inside, outside, face in decompositions(edges):
                outer = m - loops([edges[i] for i in inside])
                short = False
                for p in paths:
                    if 1 not in p and 2 not in p:
                        continue
                    if len(p) == 1:
                        short = True
                        continue
                    if len(p) != 2 or (m == 3 and 0 in p):
                        continue
                    a, b = p
                    parallel = [i for i, e in enumerate(edges) if e == (a, b, "S")]
                    assert len(parallel) == 2
                    if len({i in inside for i in parallel}) == 1:
                        short = True
                histogram[face, outer, short] += 1
                if not short:
                    assert kind == "hSS" and face == "derivative" and outer == 1
                    assert len(outside) == 1
                    leg = edges[min(outside)]
                    assert leg[2] == "S" and (3 if m == 3 else 0) in leg
                    assert len(paths) == 2
                    assert len(paths[0]) + len(paths[1]) == m + 1
                    remain.add((paths, leg))
    assert len(remain) == 2
    print("order", m, "connected types", len(seen))
    for key in sorted(histogram):
        print(*key, histogram[key])
    for case in sorted(remain):
        print("survivor", case)


def odd_input():
    cores = (
        [(0, 1, "W"), (0, 2, "h"), (1, 2, "S"), (1, 2, "S")],
        [(0, 2, "W"), (1, 2, "W"), (0, 2, "h"), (1, 1, "S")],
        [(0, 1, "W"), (2, 2, "W"), (0, 2, "h"), (1, 1, "S")],
        [(0, 1, "W"), (2, 2, "h"), (0, 2, "h"), (1, 1, "S")],
    )
    counts = Counter()
    for i, edges in enumerate(cores):
        for inside, outside, kind in decompositions(edges):
            assert i == 0
            spin = {j for j, edge in enumerate(edges) if edge[2] == "S"}
            if len(spin & inside) == 1:
                assert kind == "derivative" and outside <= spin
                counts["outer spin hexagon"] += 1
            else:
                counts["parallel " + kind] += 1
    assert counts["outer spin hexagon"] == 2
    for kind in sorted(counts):
        print("odd", kind, counts[kind])


def mul(x, y):
    return (-1) ** sum((y & ((1 << i) - 1)).bit_count() for i in range(16) if x >> i & 1), x ^ y


def check_clifford():
    # Orthogonal Clifford generators with square one. Both ends carry
    # the same spin factor 1/2, suppressed in this check.
    volume = (1 << 16) - 1
    assert mul(volume, volume) == (1, 0)
    planes = [(1 << i) | (1 << j) for i, j in combinations(range(16), 2)]
    for x in planes:
        tx, wx = mul(x, volume)
        assert wx.bit_count() == 14 and (tx, wx) == mul(volume, x)
        assert mul(x, x) == mul(wx, wx) == (-1, 0)
        for y in planes:
            ty, wy = mul(y, volume)
            u, z = mul(x, y)
            v, zz = mul(wx, wy)
            assert (u, z) == (tx * ty * v, zz)
            # Adjoint transport along W and reversal of the strand.
            w, ww = mul(x, wy)
            p, pp = mul(z, volume)
            assert (ty * w, ww) == (u * p, pp)
    print("Clifford plane pairs", len(planes) ** 2)
    for n in (1, 2):
        # Species choices at the two ends on one or two circuits.
        same = sum(1 for _ in range(2**n))
        opposite = sum((-1) ** ((i & 1) + ((i >> (n - 1)) & 1)) for i in range(2**n))
        assert same - opposite == (0 if n == 1 else 4)
        print("species difference", n, same - opposite)


if __name__ == "__main__":
    for m in (3, 4):
        count(m)
    odd_input()
    check_clifford()
