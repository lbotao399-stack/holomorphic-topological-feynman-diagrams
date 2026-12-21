"""Compare source Wick signs with the two determinants of the planar reduction."""

from fractions import Fraction
from itertools import permutations
from math import prod
from random import Random

from htk import brute
from htk.graph import Graph
from htk.linalg import det


def sign(words):
    return (-1) ** sum(x > y for i, x in enumerate(words) for y in words[i + 1 :])


def sample(n, rng):
    # A theta, a triangular prism or a pentagonal prism, with four hard insertions.
    m = n - 1
    edges = (
        [(0, 1)] * 3
        if m == 1
        else (
            [(j * m + i, j * m + (i + 1) % m) for j in range(2) for i in range(m)]
            + [(i, i + m) for i in range(m)]
        )
    )
    hard = list(range(2 * m, 2 * m + 4))
    for v in hard:
        i = rng.randrange(len(edges))
        x, y = edges[i]
        edges[i] = (x, v)
        edges.append((v, y))
    rng.shuffle(edges)
    edges = [e if rng.randrange(2) else e[::-1] for e in edges]
    rng.shuffle(hard)
    graph = Graph(2 * m + 4, edges)
    flags = [[] for _ in range(graph.nv)]
    for i, (s, t) in enumerate(edges):
        flags[s].append(2 * i)
        flags[t].append(2 * i + 1)
    for j, v in enumerate(hard):
        flags[v].append(2 * graph.ne + j)
    for f in flags:
        rng.shuffle(f)
    return graph, flags, hard


def cotree(graph, rng):
    order = list(range(graph.ne))
    rng.shuffle(order)
    permuted = Graph(graph.nv, [graph.edges[i] for i in order])
    return {order[i] for i in permuted.cotree()}


def bits(mask):
    return [i for i in range(3) if mask >> i & 1]


def core_slots(graph, hard, marks, kind):
    # Coordinate i has one external root. On its complementary tree it must
    # occur at the child end of every edge, yielding exactly one state.
    state = [0] * (2 * graph.ne) + ([0, 1, 2, 4] if kind == "H" else [0, 0, 0, 7])
    for i in range(3):
        adj = [[] for _ in range(graph.nv)]
        for e, (a, b) in enumerate(graph.edges):
            if i not in marks[e]:
                adj[a].append((b, 2 * e + 1))
                adj[b].append((a, 2 * e))
        start = hard[i + 1 if kind == "H" else 3]
        seen = {start}
        stack = [start]
        while stack:
            for b, slot in adj[stack.pop()]:
                if b not in seen:
                    seen.add(b)
                    stack.append(b)
                    state[slot] |= 1 << i
        assert len(seen) == graph.nv
    return state


def vector(mask):
    # For a normal two-form basis element, return its signed vector index.
    assert mask.bit_count() == 2
    i = bits(7 ^ mask)[0]
    return i, (-1) ** i


def wick(graph, flags, hard, marks, kind):
    state = core_slots(graph, hard, marks, kind)
    odd = []
    value = 1
    for vs in flags:
        a, b, c = (state[j] for j in vs)
        word = bits(a) + bits(b) + bits(c)
        assert sorted(word) == [0, 1, 2]
        value *= (-1) ** b.bit_count() * sign(word)
        odd.extend(j for j in vs if state[j].bit_count() % 2 == 0)
    # In the original order append each second piece of a subdivision.
    pairs = [[2 * i, 2 * i + 1] for i in range(graph.ne)]
    for e, mark in enumerate(marks):
        x = state[2 * e]
        last = e
        for i in mark:
            assert not x >> i & 1
            left, right = 7 ^ x, x | (1 << i)
            if left.bit_count() == 2:
                j, y = vector(left)
                k, z = vector(right)
                value *= y * z * sign([i, j, k])
                odd.extend([len(state), len(state) + 1])
            else:
                assert sorted((left, right)) == [1 << i, 7]
            pairs[last][1] = len(state)
            pairs.append([len(state) + 1, 2 * e + 1])
            last = len(pairs) - 1
            state.extend([left, right])
            x = right
    tails = []
    for a, b in pairs:
        x, y = state[a], state[b]
        assert x ^ y == 7
        if x.bit_count() % 2:
            a, b, x, y = b, a, y, x
        tails.append(a)
        if x:
            value *= vector(x)[1]
    # Left odd derivatives act rightmost first, followed by external order.
    tails.reverse()
    tails.extend(2 * graph.ne + i for i in range(1 if kind == "H" else 3))
    assert sorted(tails) == sorted(odd)
    return value * sign(odd) * sign(tails)


def four_loop_density():
    E = [
        (0, 1),
        (6, 2),
        (9, 1),
        (1, 4),
        (5, 3),
        (3, 8),
        (6, 5),
        (2, 0),
        (8, 4),
        (9, 2),
        (5, 4),
        (3, 7),
        (7, 0),
    ]
    G = Graph(10, E)
    hard = [(1, 0), (0, 1), (2, 3), (-3, -4)]
    t = [1] * 13
    flags = [
        [2 * e + (v == b) for e, (a, b) in enumerate(E) if v in (a, b)]
        for v in range(10)
    ]
    for i in range(4):
        flags[6 + i].append(26 + i)
    P = sign([i for v in flags for i in v])
    ans = 0
    for perm in permutations(range(4)):
        lam = {6 + i: hard[j] for i, j in enumerate(perm)}
        y = brute.currents(G, t, lam)
        z = []
        for f in flags:
            a, b = f[:2]
            p, q = y[a // 2], y[b // 2]
            z.append((-1) ** (a + b) * (p[0] * q[1] - p[1] * q[0]))
        D = brute.density(G, t, lam, T=1)
        assert D.radicand == 297
        ans += P * sign(perm) * prod(z) * D.coeff
    print("Alternating four-loop density times sqrt(297)", ans)
    assert ans == Fraction(-11161887531394304881280, 1880947621600498003943077291928313)


def main():
    assert __debug__
    assert 1024 * 24**3 == 384 * 4096 * 9
    four_loop_density()
    rng = Random(297)
    for n in (2, 4, 6):
        answers = []
        for _ in range(40):
            graph, flags, hard = sample(n, rng)
            C = graph.cycle_matrix()
            marks = [[] for _ in graph.edges]
            for i in range(3):
                for e in cotree(graph, rng):
                    marks[e].append(i)
            for mark in marks:
                rng.shuffle(mark)
            column = [(e, i) for e, block in enumerate(marks) for i in block]
            minor = det(
                [
                    [row[e] * int(i == j) for e, j in column]
                    for i in range(3)
                    for row in C
                ]
            )
            P = sign([i for v in flags for i in v])
            assert abs(minor) == 1
            for kind, sgn in [("H", -1), ("T", 1)]:
                w = wick(graph, flags, hard, marks, kind)
                answers.append(w)
                assert w == sgn * P * minor, (n, kind, w, sgn * P * minor, marks)
        print(
            n,
            "loops",
            len(answers),
            "checks",
            answers.count(1),
            "positive",
            answers.count(-1),
            "negative",
        )


if __name__ == "__main__":
    main()
