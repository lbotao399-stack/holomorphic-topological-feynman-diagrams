"""Independent exact reduction for 8.20. Input is the public list of edges and orders."""

import ast
from collections import Counter
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations
from pathlib import Path

from flint import fmpz_mpoly_ctx
from graphs import adjacency, components


def inputs():
    source = Path(__file__).resolve().parents[2] / "foundations/periods/RING.md"
    for line in source.read_text(encoding="utf-8").splitlines():
        if line.startswith(("| 3 | ", "| 4 | ", "| 5 | ")):
            data = [s.strip() for s in line.split("|")[1:-1]]
            if len(data) != 15:
                continue
            edges = [tuple(map(int, s)) for s in data[-1].split()]
            order = ast.literal_eval(data[11]) if data[8] == "yes" else None
            yield (int(data[0]), int(data[1])), edges, order


def labeled(degrees, i=0, prefix=()):
    """Edge decisions at vertex i close that degree permanently."""
    v = len(degrees)
    if i == v:
        yield adjacency(v, prefix)
        return
    allowed = [j for j in range(i + 1, v) if degrees[j]]
    if any(degrees[j] > v - i - 1 for j in allowed):
        return
    for reach in combinations(allowed, degrees[i]):
        left = list(degrees)
        for j in reach:
            left[j] -= 1
        yield from labeled(left, i + 1, prefix + tuple((i, j) for j in reach))


def complete(records):
    for h in (3, 4, 5):
        assigned = {}
        for (loops, index), edges, _ in records:
            if loops != h:
                continue
            v = len(edges) - h + 1
            g = adjacency(v, edges)
            assert len(g) == v and min(row.bit_count() for row in g) >= 3
            for perm in permutations(range(v)):
                degrees = [g[i].bit_count() for i in perm]
                if degrees != sorted(degrees):
                    continue
                rows = tuple(
                    sum(1 << j for j, other in enumerate(perm) if g[i] & (1 << other))
                    for i in perm
                )
                assert assigned.setdefault(rows, index) == index
        # Exhaust all simple degree sequences and all graphs in sorted degree labels.
        observed = Counter()
        for v in range(4, 2 * h - 1):
            for degrees in combinations_with_replacement(range(3, v), v):
                if sum(degrees) != 2 * (h + v - 1):
                    continue
                for g in labeled(degrees):
                    if any(
                        len(list(components(g, ((1 << v) - 1) ^ (1 << i)))) != 1
                        for i in range(v)
                    ):
                        continue
                    observed[assigned[g]] += 1
        assert sum(observed.values()) == len(assigned)
        assert len(observed) == {3: 1, 4: 3, 5: 14}[h]
        print(
            f"h={h} simple biconnected cores={len(observed)}, sorted labellings={len(assigned)}"
        )


def spanning(edges):
    n = max(map(max, edges)) + 1
    for tree in combinations(range(len(edges)), n - 1):
        comp = list(range(n))
        for e in tree:
            x, y = (comp[u] for u in edges[e])
            if x == y:
                break
            comp = [x if i == y else i for i in comp]
        else:
            yield tree


def reduction(edges, order):
    n = len(edges) - 1
    assert sorted(order) == list(range(n + 1))
    ring = fmpz_mpoly_ctx.get(tuple(f"x{i}" for i in range(n)))
    graph = ring.from_dict(
        {tuple(int(i not in tree) for i in order[:-1]): 1 for tree in spanning(edges)}
    )

    def separate(f, i):
        if f.degrees()[i] > 1:
            return None
        return f.derivative(i), f.subs({i: 0})

    def step(keys, i, filter_set):
        # Dropping an entire parent gives an upper bound on the Fubini intersection.
        # No individual resultant or factor is omitted from an accepted parent.
        if keys is None or len(keys) > 50:
            return None
        pairs = []
        for f in keys.values():
            pair = separate(f, i)
            if pair is None:
                return None
            pairs.append(pair)
        result = {}

        def update(f):
            if len(f) > 1:
                for piece, _ in f.factor()[1]:
                    if len(piece) > 1:
                        # FLINT factors are primitive. Normalize associates explicitly.
                        if piece.leading_coefficient() < 0:
                            piece = -piece
                        key = tuple(piece.terms())
                        if filter_set is None or key in filter_set:
                            result[key] = piece

        both = []
        for a, b in pairs:
            update(a)
            update(b)
            if a and b:
                for c, d in both:
                    update(a * d - b * c)
                both.append((a, b))
            if filter_set is not None and len(result) == len(filter_set):
                break
        return result

    @lru_cache(None)
    def reduce(indices):
        if not indices:
            return {tuple(graph.terms()): graph}
        curr = None
        parents = [
            (i, reduce(tuple(j for j in indices if i != j))) for i in reversed(indices)
        ]
        for i, cand in sorted(parents, key=lambda p: len(p[1]) if p[1] else 0):
            out = step(cand, i, curr)
            if out is not None:
                curr = out
        return curr

    sizes = []
    letters = set()
    for i in range(n):
        vals = reduce(tuple(range(i)))
        assert vals is not None
        sizes.append(len(vals))
        for f in vals.values():
            pair = separate(f, i)
            assert pair is not None
            a, b = pair
            if not a:
                continue
            if not b:
                letters.add("0")
                continue
            # Successive zero limits are lexicographic valuations in the remaining variables.
            la, lb = min(a.terms()), min(b.terms())
            if la[0] == lb[0]:
                assert la[1] == lb[1]
                letters.add("-1")
            elif la[0] < lb[0]:
                letters.add("0")
            else:
                letters.add("infinity")
    reduce.cache_clear()
    return sizes, sorted(letters)


if __name__ == "__main__":
    rows = list(inputs())
    assert len(rows) == 18
    complete(rows)
    verified = []
    for ident, es, order in rows:
        if order is not None:
            sizes, limits = reduction(es, order)
            print(
                f"{ident} sizes={sizes}, successive limits={','.join(limits)}",
                flush=True,
            )
            verified.append(ident)
    assert verified == [
        (3, 0),
        (4, 0),
        (4, 1),
        (5, 0),
        (5, 2),
        (5, 3),
        (5, 4),
        (5, 5),
        (5, 6),
        (5, 7),
    ]
    print("10 Fubini certificates verified; 8 other cores outside Theorem 8.20")
