"""Source reach by chordal supergraphs, and rooted half-space census."""

from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, permutations, product
from math import comb

from bv import det, sign


def vertices(mask):
    while mask:
        bit = mask & -mask
        yield bit.bit_length() - 1
        mask ^= bit


def adjacency(v, edges):
    g = [0] * v
    for i, j in edges:
        g[i] |= 1 << j
        g[j] |= 1 << i
    return tuple(g)


def neighborhood(g, s):
    out = 0
    for i in vertices(s):
        out |= g[i]
    return out & ~s


def components(g, s):
    while s:
        c = s & -s
        while extra := (neighborhood(g, c) & s):
            c |= extra
        yield c
        s ^= c


def clique(g, s):
    return all((g[i] & s) == (s ^ (1 << i)) for i in vertices(s))


def canonical(g, root=-1, walls=0):
    """Group permutations by degree and decoration before writing a graph."""
    colors = {}
    for i, nbr in enumerate(g):
        key = (i == root, bool(walls & (1 << i)), nbr.bit_count())
        colors.setdefault(key, []).append(i)
    labels = tuple(sorted(colors))
    blocks = [list(permutations(colors[c])) for c in labels]

    def encode(chunks):
        order = sum(chunks, ())
        return tuple(
            sum(1 << j for j, x in enumerate(order) if g[v] & (1 << x)) for v in order
        )

    return min(encode(p) for p in product(*blocks))


@lru_cache(None)
def connected(v, n):
    """Connected simple graphs, grown by leaves and non-tree edges."""
    if v == 1:
        return ((0,),) if not n else ()
    if not n:
        return tuple(
            sorted(
                {
                    canonical(
                        tuple(
                            row | (1 << (v - 1) if i == j else 0)
                            for i, row in enumerate(g)
                        )
                        + (1 << j,)
                    )
                    for g in connected(v - 1, 0)
                    for j in range(v - 1)
                }
            )
        )
    out = set()
    for g in connected(v, n - 1):
        for i, j in combinations(range(v), 2):
            if g[i] & (1 << j):
                continue
            h = list(g)
            h[i] |= 1 << j
            h[j] |= 1 << i
            out.add(canonical(h))
    return tuple(sorted(out))


def edges(g):
    return [(i, j) for i, j in combinations(range(len(g)), 2) if g[i] & (1 << j)]


def eliminate(g, remain, source):
    if remain.bit_count() == 2:
        return True
    for v in vertices(remain):
        nbr = g[v] & remain
        if nbr.bit_count() != 2 and not (
            nbr.bit_count() == 3 and not source & (1 << v)
        ):
            continue
        h = list(g)
        for u in vertices(nbr):
            h[u] |= nbr ^ (1 << u)
        propagated = source | (nbr if source & (1 << v) else 0)
        if eliminate(tuple(h), remain ^ (1 << v), propagated):
            return True
    return False


def recursion(g, source):
    @lru_cache(None)
    def ok(c):
        nb = neighborhood(g, c).bit_count()
        if nb > 3 or (nb == 3 and c & source):
            return False
        return any(
            all(ok(part) for part in components(g, c ^ (1 << v))) for v in vertices(c)
        )

    whole = (1 << len(g)) - 1
    return any(
        all(ok(part) for part in components(g, whole ^ (1 << i) ^ (1 << j)))
        for i, j in combinations(range(len(g)), 2)
    )


def chordal_masks(g):
    """A chordal completion, plus a retained subgraph of clique size <= 3."""
    v = len(g)
    all_v = (1 << v) - 1
    missing = [(i, j) for i, j in combinations(range(v), 2) if not g[i] & (1 << j)]
    allowed = 0
    for add in range(1 << len(missing)):
        graph = list(g)
        for k in vertices(add):
            i, j = missing[k]
            graph[i] |= 1 << j
            graph[j] |= 1 << i
        live = all_v
        fours = []
        while live:
            for i in vertices(live):
                s = graph[i] & live
                if s.bit_count() <= 3 and clique(graph, s):
                    if s.bit_count() == 3:
                        fours.append(s | (1 << i))
                    live ^= 1 << i
                    break
            else:
                break
        if live:
            continue
        if not fours:
            return (1 << (1 << v)) - 1
        for u in range(all_v + 1):
            if any(c & u == c for c in fours):
                continue
            if all(
                clique(graph, neighborhood(graph, c))
                for c in components(graph, all_v ^ u)
            ):
                sub = u
                while sub:
                    allowed |= 1 << sub
                    sub = (sub - 1) & u
                allowed |= 1
    return allowed


def reach():
    for v in range(3, 7):
        count = total = good = 0
        all_v = (1 << v) - 1
        for n in range(1, comb(v, 2) - v + 2):
            for g in connected(v, n):
                if any(
                    len(list(components(g, all_v ^ (1 << i)))) != 1 for i in range(v)
                ):
                    continue
                count += 1
                masks = chordal_masks(g)
                for w in range(1 << v):
                    expected = bool(masks & (1 << w))
                    assert expected == eliminate(g, all_v, w) == recursion(g, w)
                    good += expected
                    total += 1
        assert count == {3: 1, 4: 3, 5: 10, 6: 56}[v]
        print(f"reach v={v} graphs={count} source sets={total} reachable={good}")
    a = [e for e in combinations(range(5), 2) if e != (3, 4)]
    cases = [
        (5, a, (3, 4)),
        (6, a + [(0, 5), (4, 5)], (3, 5)),
        (6, [(i, j) for i, j in combinations(range(6), 2) if i // 2 != j // 2], ()),
        (
            10,
            [(5 * k + i, 5 * k + (i + 1) % 5) for i in range(5) for k in range(2)]
            + [(i, i + 5) for i in range(5)],
            (),
        ),
    ]
    for v, es, src in cases:
        g = adjacency(v, es)
        w = sum(1 << i for i in src)
        assert not recursion(g, w) and not eliminate(g, (1 << v) - 1, w)
        if src:
            assert recursion(g, 0)
    print("four obstruction tests and two unsourced controls passed")


def mixed_count(g, fixed, n):
    """Worst full-rank normal image on every connected induced subset."""
    for s in range(1, (1 << len(g)) - 1):
        if s.bit_count() < 2 or len(list(components(g, s))) != 1:
            continue
        size = sum((g[i] & s).bit_count() for i in vertices(s)) // 2
        cycles = size - s.bit_count() + 1
        extra = max((s & fixed).bit_count() - 1, 0) if fixed else -int(cycles == n)
        if 3 * cycles + extra >= size:
            return False
    return True


def tangential(g):
    """Use all directed simple cycles and two-by-two minors of the projection."""
    es = edges(g)

    def explore(path):
        for w in vertices(g[path[-1]]):
            if w == path[0] and len(path) >= 3 and path[1] < path[-1]:
                pairs = set(zip(path, path[1:] + [w]))
                yield [int((i, j) in pairs) - int((j, i) in pairs) for i, j in es]
            elif w > path[0] and w not in path:
                yield from explore(path + [w])

    cycles = [c for i in range(len(g)) for c in explore([i])]
    if len(cycles) == 1:
        return False
    assert len(cycles) in (2, 3)
    a, b = cycles[:2]

    def gram(x, y):
        return sum((k + 2) * u * v for k, (u, v) in enumerate(zip(x, y)))

    aa, ab, bb = gram(a, a), gram(a, b), gram(b, b)
    two = {}
    for i, j in combinations(range(len(es)), 2):
        entry = bb * a[i] * a[j] - ab * (a[i] * b[j] + b[i] * a[j]) + aa * b[i] * b[j]
        two[i, j] = (a[i] * b[j] - a[j] * b[i]) * entry
    for i, j, k, l in combinations(range(len(es)), 4):
        assert (
            two[i, j] * two[k, l] - two[i, k] * two[j, l] + two[i, l] * two[j, k] == 0
        )
    assert any(two.values()) == (len(cycles) == 3)
    return any(two.values())


def half_space():
    total = split = 0
    targets = {(1, 0): (1, 2, 7), (1, 1): (1, 5, 15), (2, 0): (2, 19), (2, 1): (5, 69)}
    old_counts = {
        (1, 0): (1, 2, 7),
        (1, 1): (1, 3, 8),
        (2, 0): (2, 19),
        (2, 1): (5, 50),
    }
    for (n, root_wall), target in targets.items():
        counts = []
        restricted = []
        for b, want in enumerate(target):
            v = 2 * n + 1 + b + root_wall
            seen = set()
            for g in connected(v, n):
                for r in range(v):
                    for walls in combinations([i for i in range(v) if i != r], b):
                        fixed = sum(1 << i for i in walls) | (root_wall << r)
                        if mixed_count(g, fixed, n):
                            seen.add(canonical(g, r, fixed))
            assert len(seen) == want, (n, root_wall, b, len(seen))
            restricted.append(sum(g[-1].bit_count() >= 2 for g in seen))
            total += len(seen)
            counts.append(len(seen))
            for g in seen:
                nonzero = tangential(g)
                if n == 1:
                    assert not nonzero
                else:
                    split += not nonzero
        assert tuple(restricted) == old_counts[n, root_wall]
        print(
            f"half-space n={n} root on wall={root_wall}: {counts}, excluding root leaves {restricted}"
        )
    assert (total, split) == (126, 4)
    print(
        f"tangential square vanishes on {total} rooted classes, split two-cycle spaces={split}"
    )


def witness():
    # Exact signed incidence rank by row elimination on every edge subset.
    es = [(0, 2), (1, 2), (2, 3), (3, 4), (1, 4)]

    def nullity(sub, negative, fixed):
        basis = {}
        for i in vertices(sub):
            x, y = es[i]
            row = [
                F(int(x == v) - sign(negative >> i) * int(y == v))
                for v in range(5)
                if v not in fixed
            ]
            for j, val in enumerate(row):
                if not val:
                    continue
                if j not in basis:
                    basis[j] = [z / val for z in row]
                    break
                row[:] = [a - val * b for a, b in zip(row, basis[j])]
        return sub.bit_count() - len(basis)

    count = 0
    for negative in range(32):
        assert nullity(31, negative, {0, 1}) == 2
        assert nullity(31, 0, {0}) == 1
        for sub in range(1, 31):
            left = 2 * nullity(sub, 0, {0}) + nullity(sub, negative, {0, 1})
            assert left <= sub.bit_count() - 1
            count += 1
    print("C4 with root leaf: full ranks 32/32, proper subset inequalities", count)


def normal_cycles():
    count = nonzero = 0
    for m in range(2, 11):
        # Character convolution on the sign cube of the signed incidence determinant.
        table = []
        for mask in range(1 << m):
            row = [
                [
                    int(i == j) - sign(mask >> i) * int(j == (i + 1) % m)
                    for j in range(m)
                ]
                for i in range(m)
            ]
            table.append(int(det(row) > 0))
        for i in range(m):
            for j in range(1 << m):
                if j & (1 << i):
                    continue
                k = j | (1 << i)
                table[j], table[k] = table[j] + table[k], table[j] - table[k]
        for mask, value in enumerate(table):
            expected = 1 if mask == 0 else -1 if mask == (1 << m) - 1 else 0
            assert F(value, 1 << m) == F(expected, 2)
            count += 1
            nonzero += bool(value)
    print(f"normal cycles m=2..10: image choices={count}, nonzero={nonzero}")


def star():
    for t in product(range(1, 8), repeat=3):
        R = sum(t[j] * t[k] for j, k in combinations(range(3), 2))
        triangle = [F(R, x) for x in t]
        back = tuple(
            triangle[i - 2] * triangle[i - 1] / sum(triangle) for i in range(3)
        )
        assert back == t
    print("star inverse: 343 exact triples, forward map twice sends (1,1,1) to (9,9,9)")


if __name__ == "__main__":
    star()
    normal_cycles()
    witness()
    half_space()
    reach()
