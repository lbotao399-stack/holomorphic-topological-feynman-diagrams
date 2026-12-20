"""Exact sign and polynomial tests. Only the Python standard library."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, pairwise, permutations, product
from math import comb, factorial
from random import Random


def sign(x):
    return (-1) ** (x % 2)


def inversions(values):
    return sum(v > w for i, v in enumerate(values) for w in values[i + 1 :])


def det(cols):
    """Alternating multilinear contraction, columns taken in the given order."""
    if not cols:
        return 1
    a = [list(row) for row in cols]
    result = 1
    for i in range(len(a)):
        if not a[i][i]:
            for j in range(i + 1, len(a)):
                if a[j][i]:
                    a[i], a[j] = a[j], a[i]
                    result *= -1
                    break
            else:
                return 0
        pivot = a[i][i]
        result *= pivot
        for j in range(i + 1, len(a)):
            c = F(a[j][i], pivot)
            a[j] = [x - c * y for x, y in zip(a[j], a[i])]
    return result


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def weighted(base, vectors, weights):
    for v, w in zip(vectors, weights):
        base = add(base, tuple(t * w for t in v))
    return base


def split_identity():
    """Composite theta(1,D,D+1), T=0. One face has two odd loops."""
    rng = Random(20122026)
    total = sensitive = 0
    for d in range(2, 9):
        tested = 0
        while tested < 12:

            def vector(d=d):
                return tuple(rng.randrange(-7, 8) for _ in range(d))

            u = [vector() for _ in range(d - 1)]
            v = [vector() for _ in range(d)]
            w = vector()
            # Integrate the inner polygon against the outer simplex.
            # Each of the D+1 extreme currents occurs with probability 1/(D+1).
            current = w
            evaluations = [det([w] + u)]
            for momentum in v:
                current = add(current, momentum)
                evaluations.append(det([current] + u))
            short = F(sum(evaluations) * det(v), (d + 1) * factorial(d) ** 2)
            if not short:
                continue
            # Collapse each edge of the long path. Rebuild the sources afresh.
            long_terms = []
            for i in range(d + 1):
                folded = v[:]
                if i == d:
                    folded.pop()
                elif i:
                    folded[i - 1 : i + 1] = [add(v[i - 1], v[i])]
                else:
                    folded.pop(0)
                z = w if i else add(w, v[0])
                for path in (u, folded):
                    z = weighted(z, path, [F(d - j, d) for j in range(1, d)])
                # The cycle orientation cancels the ordered two-loop character.
                val = F(
                    det([z] + folded) * det([z] + u),
                    factorial(d - 1) * factorial(d + 1),
                )
                long_terms.append(sign(i + 1) * val)
            assert short + sum(long_terms) == 0
            if comb(d, 2) % 2:
                assert short - sum(long_terms) != 0
                sensitive += 1
            tested += 1
            total += 1
    print(
        f"theta(1,D,D+1) D=2..8: {total} exact identities, "
        f"{sensitive} detect omitted cycle character"
    )


def groups(vertices, edge_list, d):
    """Find nonzero candidate faces directly by both local counts."""

    def allowed(nodes, edges):
        if len(nodes) < 2 or (d - 1) * len(edges) != d * (len(nodes) - 1) - 1:
            return False
        for size in range(2, len(nodes)):
            for subset in combinations(nodes, size):
                count = sum(x in subset and y in subset for x, y in edges)
                if (d - 1) * count > d * (size - 1) - 1:
                    return False
        return True

    for size in range(2, len(vertices)):
        for members in combinations(vertices, size):
            inside = [(x, y) for x, y in edge_list if x in members and y in members]
            if not allowed(members, inside):
                continue
            nodes = [v for v in vertices if v not in members] + [-1]
            outside = [
                (-1 if x in members else x, -1 if y in members else y)
                for x, y in edge_list
                if x not in members or y not in members
            ]
            if allowed(nodes, outside):
                yield members


def derivative(word, operators, odd):
    """Apply ordered left derivatives to one word of distinct generators."""
    word = list(word)
    value = 1
    for token in reversed(operators):
        pos = word.index(token)
        if odd[token]:
            value *= sign(sum(odd[t] for t in word[:pos]))
        word.pop(pos)
    return value, word


def face_test(d, edges, faces, marked, xp, rng):
    """Compare flat and nested Wick derivatives without a kernel evaluator."""
    p = (d + 1) % 2
    count = len(edges) - (len(edges) - 2) // d + 1
    root = count - 1
    left = tuple(range(root - marked, root))
    ordinary = tuple(range(root - marked))
    nodes = ordinary + left + (root,)
    parity = [d % 2] * len(ordinary) + list(xp)
    inputs = [[] for _ in nodes]
    odd = {}
    pairs = []
    for e, (x, y) in enumerate(edges):
        is_mark = x in left and y == root
        # Distinct names allow the derivative signs to be read before summation.
        token = (2 * e, 2 * e + 1)
        parity_end = 0 if is_mark else rng.randrange(2)
        odd[token[0]] = parity_end
        odd[token[1]] = p ^ parity_end
        if not is_mark:
            inputs[x].append(token[0])
            inputs[y].append(token[1])
        pairs.append(token)
    for i, row in enumerate(inputs):
        token = -1 - i
        odd[token] = (parity[i] + sum(odd[t] for t in row)) % 2
        row.append(token)
        rng.shuffle(row)

    def apply(order, args, ids, marks):
        data = {i: list(args[i]) for i in order}
        for i in reversed(marks):
            a, b = pairs[edges.index((i, root))]
            data[i].append(a)
            data[root].insert(0, b)
        return derivative(
            [t for v in order for t in data[v]], [t for e in ids for t in pairs[e]], odd
        )

    direct, survivors = apply(nodes, inputs, range(len(edges)), left)
    ratios = {}
    for members in faces:
        has = tuple(i in members for i in left + (root,))
        inner = [e for e, (x, y) in enumerate(edges) if x in members and y in members]
        outer = [e for e in range(len(edges)) if e not in inner]
        pivot = max(members)
        rest = [v for v in nodes if v not in members]
        if not any(has):
            # Curvature goes in the last integrated position before the marks.
            rest.insert(len(rest) - marked - 1, pivot)
        else:
            rest.append(pivot)
            rest.sort()
        inner_marks = [i for i in left if i in members and root in members]
        outer_marks = [i for i in left if i not in inner_marks]
        assert all(i in rest for i in outer_marks)
        first, output = apply(members, inputs, inner, inner_marks)
        new = list(inputs)
        new[pivot] = output
        second, result = apply(rest, new, outer, outer_marks)
        assert set(result) == set(survivors)
        reorder = inversions([survivors.index(t) for t in result if odd[t]])
        # Outer and inner vertices are in their own actual slot orders.
        shuffle = inversions(list(members[:-1]) + rest[:-1])
        orient = sign((d + 1) * inversions(inner + outer) + d * shuffle)
        ratios[has] = ratios.get(has, set()) | {
            direct * orient * first * second * sign(reorder)
        }
    assert all(len(s) == 1 for s in ratios.values())
    return {k: next(iter(v)) for k, v in ratios.items()}


def composites(d):
    # Directed cycle of length D+2 and theta(1,D,D+1) with two junctions.
    yield [(i, (i + 1) % (d + 2)) for i in range(d + 2)]
    edges = [(0, 1)]
    for path in ([0, *range(2, d + 1), 1], [0, *range(d + 1, 2 * d + 1), 1]):
        edges.extend(pairwise(path))
    yield edges


def wick():
    rng = Random(31209)
    totals = Counter()
    for d in (2, 3, 4):
        p = (d + 1) % 2
        by_channel = {}
        for edges in composites(d):
            vertices = tuple(range(max(map(max, edges)) + 1))
            faces = list(groups(vertices, edges, d))
            # Plant marks in ordered pairs of actual adjacent half-edges.
            for root in vertices:
                neighbors = [u + v - root for u, v in edges if root in (u, v)]
                for marked in range(3):
                    for left in permutations(neighbors, marked):
                        ordinary = [v for v in vertices if v != root and v not in left]
                        rng.shuffle(ordinary)
                        sequence = ordinary + list(left) + [root]
                        remap = {v: i for i, v in enumerate(sequence)}
                        pairs = []
                        for u, v in edges:
                            if root in (u, v) and u + v - root in left:
                                u, v = u + v - root, root
                            elif rng.randrange(2):
                                u, v = v, u
                            pairs.append((remap[u], remap[v]))
                        rng.shuffle(pairs)
                        ordered = [
                            tuple(sorted(remap[i] for i in subset)) for subset in faces
                        ]
                        for parities in product((0, 1), repeat=marked + 1):
                            ratios = face_test(d, pairs, ordered, marked, parities, rng)
                            for flag, ratio in ratios.items():
                                key = (marked, parities, flag)
                                assert by_channel.setdefault(key, ratio) == ratio
                                totals[marked] += 1
        for (marks, parities, flag), observed in by_channel.items():
            if marks == 0:
                target = {(True,): -1, (False,): sign(p)}
                factor = 1
            elif marks == 1:
                x, _ = parities
                target = {
                    (1, 1): 1,
                    (1, 0): -1,
                    (0, 1): sign(1 + x),
                    (0, 0): sign(p * x),
                }
                factor = -sign(p * x)
                # Include the signed definition of each binary marked operation.
                if flag != (0, 0):
                    observed *= sign(p * (x + (flag == (1, 0))))
            else:
                x, y, _ = parities
                target = {
                    (0, 1, 1): 1,
                    (1, 0, 1): sign(1 + x * y),
                    (1, 1, 1): sign(p),
                    (1, 0, 0): sign(p),
                    (0, 1, 0): sign(p + x),
                    (0, 0, 1): sign(p + x + y),
                }
                target[(0, 0, 0)] = -1
                if flag in ((0, 1, 1), (1, 0, 1)):
                    observed *= sign(p * (x + y))
                factor = sign(d)
            if observed != target[flag] * factor:
                print("SIGN", d, marks, parities, flag, observed, target[flag], factor)
                raise AssertionError
        for r in range(3):
            flags = {k[2] for k in by_channel if k[0] == r}
            assert len(flags) == (2, 4, 7)[r]
    print("Wick comparisons by number of marks:", dict(sorted(totals.items())))


if __name__ == "__main__":
    split_identity()
    wick()
