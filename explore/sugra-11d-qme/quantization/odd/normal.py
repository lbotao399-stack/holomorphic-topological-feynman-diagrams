"""Exact obstruction in the truncated basic Weil complex of svect(3).

Requires NumPy and python-flint. The seed chooses test vectors and graphs.
Only spanning families certified by full rank are used in any calculation.
"""

import random
from collections import Counter, defaultdict
from functools import cache
from itertools import combinations, combinations_with_replacement, permutations, product

import flint
import numpy as np

PRIME = 1009
LEVELS = [[(4, 3), (6, 2)], [(5, 3), (7, 2)], [(6, 3), (8, 2)], [(7, 3)]]


def sign(word):
    return (-1) ** sum(i > j for i, j in combinations(word, 2))


@cache
def module(k):
    """The order-k divergence-free character, using reversed torus signs."""
    out = Counter()
    for i in range(3):
        for j in combinations_with_replacement(range(3), k):
            out[tuple(j.count(z) - (i == z) for z in range(3))] += 1
    if k:
        for j in combinations_with_replacement(range(3), k - 1):
            out[tuple(j.count(z) for z in range(3))] -= 1
    return +out


@cache
def power(k, n, exterior):
    """Newton recursion for symmetric and exterior powers."""
    if n == 0:
        return Counter({(0, 0, 0): 1})
    out = Counter()
    for t in range(1, n + 1):
        factor = -1 if exterior and t % 2 == 0 else 1
        for u, d in module(k).items():
            for z, c in power(k, n - t, exterior).items():
                out[tuple(t * i + j for i, j in zip(u, z))] += d * c * factor
    assert all(v >= 0 and v % n == 0 for v in out.values())
    return Counter({k: v // n for k, v in out.items() if v})


def profiles(p, q):
    # Record the species, jet order and multiplicity of each occupied block.
    def go(x, y, start, orders, partial):
        if not x + y:
            if orders == 0:
                yield partial
            return
        for idx in range(start, 2 * orders + 2):
            k, kind = divmod(idx, 2)
            if kind and k == 1:
                continue
            limit = x if kind else y
            if kind and k == 0:
                limit = min(limit, 3)
            for t in range(1, limit + 1):
                if orders < t * k:
                    break
                yield from go(
                    x - t * kind,
                    y - t * (1 - kind),
                    idx + 1,
                    orders - t * k,
                    partial + ((kind, k, t),),
                )

    yield from go(p, q, 0, p + q, ())


@cache
def character(blocks):
    if not blocks:
        return Counter({(0, 0, 0): 1})
    kind, k, t = blocks[-1]
    out = Counter()
    for (i, j, l), v in character(blocks[:-1]).items():
        for (u, a, w), b in power(k, t, kind).items():
            out[i + u, j + a, l + w] += v * b
    return out


@cache
def shapes(p, q):
    """Nonzero GL3 multiplicities grouped by ordered jet profile."""
    out = {}
    for seq in profiles(p, q):
        char = character(tuple(sorted(seq)))
        dim = sum(
            sign(r) * char[tuple(j - i for i, j in enumerate(r))]
            for r in permutations(range(3))
        )
        assert dim >= 0
        if dim:
            w = tuple(
                k
                for species in (1, 0)
                for kind, k, t in seq
                if kind == species
                for _ in range(t)
            )
            assert w not in out
            out[w] = dim
    return out


@cache
def group(p, w):
    blocks = []
    for block in [range(p), range(p, len(w))]:
        for order in sorted({w[i] for i in block}):
            blocks.append([i for i in block if w[i] == order])
    words = [sum(t, ()) for t in product(*(permutations(u) for u in blocks))]
    return np.array(words), np.array([sign(u[:p]) for u in words])


def random_test(w):
    # u times the symmetric power of a covector r perpendicular to u.
    vectors = np.zeros((len(w), 3), dtype=np.int64)
    covectors = np.zeros_like(vectors)
    for i, h in enumerate(w):
        k, l, m = [random.randint(-2, 2) for _ in range(3)]
        vectors[i] = (k, l, m)
        if h:
            x, y, z = [random.randint(-2, 2) for _ in range(3)]
            covectors[i] = (l * z - m * y, m * x - k * z, k * y - l * x)
    return vectors @ covectors.T


def diagram(w):
    targets = [i for i, v in enumerate(w) for _ in range(v)]
    for _ in range(1000):
        random.shuffle(targets)
        if all(i != j for i, j in enumerate(targets)):
            return tuple(targets)
    raise RuntimeError("Failed to draw a loop-free graph")


def evaluator(p, w, tests):
    # Each dot product is a 3 by 3 determinant. Its maximum on this
    # cube occurs at a vertex and there has magnitude at most 32.
    perms, signs = group(p, w)
    mat = np.stack(tests)
    assert abs(mat).max() <= 32 and 32 ** len(w) * len(signs) < 2**63

    def evaluate(g):
        return mat[:, perms, perms[:, g]].prod(axis=2) @ signs

    return evaluate


def basis(p, w, dim):
    tests = [random_test(w) for _ in range(2 * dim + 10)]
    evaluate = evaluator(p, w, tests)
    pivots = {}
    graphs = []
    for _ in range(10000):
        g = diagram(w)
        if g in graphs:
            continue
        col = evaluate(g) % PRIME
        for j, e in pivots.items():
            if col[j]:
                col = (col - col[j] * e) % PRIME
        if col.any():
            j = np.flatnonzero(col)[0]
            pivots[j] = col * pow(int(col[j]), -1, PRIME) % PRIME
            graphs.append(g)
            if len(graphs) == dim:
                return graphs, [tests[k] for k in pivots]
    raise RuntimeError("Failed to span the invariant space")


def normalize(g, exterior, order=None):
    """Sort by species then jet order, tracking the exterior sign."""
    if order is None:
        order = list(range(len(g)))
    w = tuple(g.count(i) for i in range(len(g)))
    if any(w[i] == 1 for i in exterior):
        return
    u = sorted(order, key=lambda i: (i not in exterior, w[i]))
    p = len(exterior)
    sh = tuple(w[i] for i in u)
    if sh not in shapes(p, len(g) - p):
        return
    factor = sign([order.index(i) for i in u[:p]])
    return (p, sh), tuple(u.index(g[i]) for i in u), factor


def differential(p, g):
    n = len(g)
    for i in range(n):
        factor = (-1) ** min(i, p)
        # X -> Y, retaining only outputs of Y-count at most three.
        if i < p and n - p < 3:
            term = normalize(g, set(range(p)) - {i})
            if term:
                yield (*term[:2], term[2] * factor)
        # Insert a new vector in front of vertex i and differentiate
        # vertex i once by it. Distribute all old derivative slots.
        sources = [j for j in range(n) if g[j] == i]
        for mask in range(1 << len(sources)):
            a = list(g) + [i]
            order = list(range(n))
            order.insert(i, n)
            for j, k in enumerate(sources):
                if mask >> j & 1:
                    a[k] = n
            for x, sgn in [(n, -1)] + ([(i, 1)] if i >= p else []):
                term = normalize(a, set(range(p)) | {x}, order)
                if term:
                    yield (*term[:2], factor * sgn * term[2])


def target(k):
    """Three curvature insertions into disjoint trace cycles of length k."""
    cycles = [i + 1 if (i + 1) % k else i + 1 - k for i in range(6)]
    for pos in combinations(range(6), 3):
        order = []
        for i in range(6):
            if i in pos:
                order.append(6 + pos.index(i))
            order.append(i)
        term = normalize(cycles + list(pos), set(pos) | set(range(6, 9)), order)
        if term:
            # Three remaining factors -Y_1.
            yield (*term[:2], -term[2])


def column(terms):
    out = defaultdict(Counter)
    for key, g, s in terms:
        out[key][g] += s
    return out


def assemble(src, dst, index):
    unit = src is None
    if unit:
        cols = [
            column([((p, w), g, 1)])
            for (p, w), (graphs, _) in dst.items()
            for g in graphs
        ]
    else:
        cols = [
            column(differential(p, g))
            for (p, w), (graphs, _) in src.items()
            for g in graphs
        ]
        if index == 1:
            cols.extend(column(target(k)) for k in [2, 3])
    mat = []
    for (p, w), (_, tests) in dst.items():
        evaluate = cache(evaluator(p, w, tests))

        def entries(col, p=p, w=w, tests=tests, evaluate=evaluate):
            out = [0] * len(tests)
            for g, k in col[p, w].items():
                if k:
                    for i, x in enumerate(evaluate(g)):
                        out[i] += k * int(x)
            return out

        mat.extend(zip(*(entries(col) for col in cols)))
    return flint.fmpz_mat(mat)


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    random.seed(338923)
    spaces = []
    for level in LEVELS:
        spaces.append(
            {
                (p, w): basis(p, w, dim)
                for p, q in level
                for w, dim in shapes(p, q).items()
            }
        )
        print("dimensions", [(p, q, sum(shapes(p, q).values())) for p, q in level])
    previous = None
    for j in range(3):
        src, dst = spaces[j : j + 2]
        mat = assemble(src, dst, j)
        mod = flint.nmod_mat(mat, PRIME)
        tests = flint.nmod_mat(assemble(None, dst, j), PRIME)
        expected = [105, 122, 83][j]
        assert mat.rank() == mod.rank() == expected
        print("matrix", mat.nrows(), mat.ncols(), "integer and modular rank", expected)
        if j == 1:
            for k in (0, 1):
                sub = flint.fmpz_mat(
                    [[mat[r, c] for c in range(225 + k)] for r in range(205)]
                )
                assert sub.rank() == flint.nmod_mat(sub, PRIME).rank() == 120 + k
                print("with", k, "trace columns", sub.rank())
            # The two added columns are not differential sources.
            plain = flint.nmod_mat(
                flint.fmpz_mat([[mat[r, c] for c in range(225)] for r in range(205)]),
                PRIME,
            )
        else:
            plain = mod
        if previous is not None:
            assert (plain * previous).rank() == 0
            print("consecutive product rank 0 modulo", PRIME)
        previous = tests.inv() * mod
    assert 225 == 105 + 120 and 205 == 120 + 83 + 2


if __name__ == "__main__":
    main()
