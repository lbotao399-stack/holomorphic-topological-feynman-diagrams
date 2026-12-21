"""Exact restriction of all G^8 vertices to the Spin(8) section."""
import sys
from collections import Counter
from functools import cache, reduce
from itertools import permutations
from math import factorial, prod
from operator import xor

import numpy as np
from sympy import Matrix, Rational

from source import action


def sign(labels):
    return (-1)**sum(x > y for j, x in enumerate(labels) for y in labels[j+1:])


def dot(x, i):
    return (x & i).bit_count() % 2


PLANES = {tuple(x for x in range(8) if dot(x, i) == offset): i
          for i in range(1, 8) for offset in (0, 1)}
ZERO = (0,)*7


def tensor():
    table = np.zeros((8,)*4, np.int8)
    for plane, i in PLANES.items():
        assert sign(plane + tuple(x for x in range(8) if x not in plane)) == 1
        for p in permutations(plane):
            table[p] = sign(p)*i
    return table


TABLE = tensor()


def affine_maps():
    planes = sorted((p for p in PLANES if 0 in p), key=PLANES.get)
    for x, y, z in permutations(range(8), 3):
        first = (x, y, z, x ^ y ^ z)
        offset = x ^ min(set(range(8)) - set(first))
        mapping = first + tuple(i ^ offset for i in first)
        assert sign(mapping) == 1
        yield tuple(int(TABLE[tuple(mapping[j] for j in p)]) for p in planes)


AFFINE = tuple(affine_maps())
assert Counter(m[3] for m in AFFINE) == {i: 24 for i in range(-7, 8) if i}


def components(word):
    rest = set(range(len(word)))
    while rest:
        seen = {min(rest)}
        while True:
            edges = set().union(*(word[i][1] for i in seen))
            group = {i for i in rest if edges.intersection(word[i][1])}
            if group == seen:
                break
            seen = group
        rest -= seen
        yield tuple(word[i] for i in sorted(seen))


def tree(word, pinned):
    """A spanning tree after removing the prescribed vertex, child labels first."""
    remaining = set(range(len(word))) - {pinned}
    root = min(remaining)
    queue = [root]
    remaining.remove(root)
    edges = []
    for parent in queue:
        for child in sorted(remaining):
            common = set(word[parent][1]).intersection(word[child][1])
            if common:
                edges.append((child, min(common)))
                queue.append(child)
                remaining.remove(child)
    if remaining:
        return None
    return root, edges[::-1]


def xor_colors(word, pin, fixed, plan):
    """Solve the binary zero-sum equation at every vertex."""
    root, edges = plan
    free = sorted(set("".join(w for _, w in word)) - set(word[pin][1])
                  - {e for _, e in edges})
    size = 8**len(free)
    index = np.arange(size, dtype=np.int32)
    colors = {e: ((index >> (3*i)) & 7).astype(np.uint8)
              for i, e in enumerate(free)}
    colors.update(zip(word[pin][1], fixed))
    for i, last in edges:
        colors[last] = reduce(xor, (colors[e] for e in word[i][1] if e != last))
    assert np.all(reduce(xor, (colors[e] for e in word[root][1])) == 0)
    return size, colors


def add(target, source, scalar=1):
    for m, n in source.items():
        target[m] += scalar*n
    return target


def times(left, right):
    result = Counter()
    for a, m in left.items():
        for b, n in right.items():
            result[tuple(i+j for i, j in zip(a, b))] += m*n
    return result


@cache
def restore(exponents):
    """Sum over all allowed ordered values at the selected vertex."""
    answer = Counter()
    for image in AFFINE:
        out = [0]*7
        phase = 1
        for exponent, j in zip(exponents, image):
            out[abs(j)-1] = exponent
            if j < 0 and exponent & 1:
                phase = -phase
        answer[tuple(out)] += phase
    return {m: v for m, v in answer.items() if v}


def contract(word):
    assert all(t == "G" and len(set(w)) == 4 for t, w in word)
    pin, plan = next((i, p) for i in range(len(word)) if (p := tree(word, i)))
    size, colors = xor_colors(word, pin, (0, 1, 2, 3), plan)
    value = np.ones(size, dtype=np.int8)
    # Total degree at most 8, so base-nine digits add without any carries.
    code = np.zeros(size, dtype=np.int32)
    digit = np.array([0] + [9**i for i in range(7)], dtype=np.int32)
    for _, w in word:
        entry = TABLE[tuple(colors[e] for e in w)]
        value *= np.sign(entry)
        code += digit[np.abs(entry)]
    pairs, counts = np.unique(code[value != 0] * value[value != 0],
                              return_counts=True)
    result = Counter()
    for k, n in zip(pairs.tolist(), counts.tolist()):
        powers = tuple(abs(k)//(9**i) % 9 for i in range(7))
        assert sum(powers) == len(word)
        add(result, restore(powers), n if k > 0 else -n)
    return {m: v for m, v in result.items() if v}


def clifford(a, b):
    return ((-1)**sum(i > j for i in a for j in b), a ^ b)


def gamma_signs():
    planes = {j: frozenset(p) for p, j in PLANES.items() if 0 in p}
    signs = []
    for i, p in sorted(planes.items()):
        assert clifford(p, p) == (1, frozenset())
        assert all(clifford(p, q) == clifford(q, p) for q in planes.values())
        block, phase = frozenset(), 1
        for bit in (1, 2, 4):
            if bit & i:
                factor, block = clifford(block, planes[bit])
                phase *= factor
        assert block == p or block == frozenset(range(8)) - p
        signs.append(phase)
    return signs


def powers(degree, n=7):
    if n == 1:
        yield (degree,)
    else:
        for i in range(degree+1):
            for tail in powers(degree-i, n-1):
                yield (i, *tail)


@cache
def trace(k):
    signs = gamma_signs()
    ans = {}
    for m in powers(k):
        if reduce(xor, (i for i, j in enumerate(m, 1) if j & 1), 0):
            continue
        c = prod(f**j for f, j in zip(signs, m))
        ans[m] = 8*(2**k)*factorial(k)*c // prod(map(factorial, m))
    return ans


def spectral_basis():
    partitions = ((8,), (6, 2), (5, 3), (4, 4), (4, 2, 2),
                  (3, 3, 2), (2, 2, 2, 2))
    return {p: reduce(times, (trace(i) for i in p)) for p in partitions}


def evaluate(poly, coeff):
    return sum(v*prod(c**i for c, i in zip(coeff, m)) for m, v in poly.items())


def calculate(data, check=None):
    graphs = data["g080"]
    assert len(graphs) == 147
    total = Counter()
    counts = Counter()
    for c, word in graphs:
        blocks = tuple(components(word))
        counts[tuple(sorted(map(len, blocks)))] += 1
        result = reduce(times, (contract(w) for w in blocks))
        if check is not None:
            check(word, result)
        add(total, result, c)
    print("components", sorted(counts.items()))
    print("Clifford signs", gamma_signs())
    print("G^8, sum on one pair", evaluate(total, (1, 0, 0, 0, 0, 0, 0)))
    basis = spectral_basis()
    monomials = list(powers(8))
    matrix = Matrix([[b.get(m, 0) for b in basis.values()] for m in monomials])
    rhs = Matrix([Rational(total[m]) for m in monomials])
    pivots = matrix.T.rref()[1]
    assert len(pivots) == 7
    solved = matrix[list(pivots), :].inv()*rhs[list(pivots), :]
    assert matrix*solved == rhs and len(monomials) == 3003
    print("exact monomial identities", len(monomials))
    for p, c in zip(basis, solved):
        print("traces", p, c)
    # Newton's recursion in the traceless power sums. Check the norm remainder.
    determinant = Matrix([-Rational(1, 8), Rational(1, 12), Rational(1, 15),
                          Rational(1, 32), -Rational(1, 32), -Rational(1, 36),
                          Rational(1, 384)])
    remainder = solved - Rational(9, 64)*determinant
    assert list(remainder) == [0, Rational(190383011, 983040), 0, 0,
                               -Rational(71068573, 786432), Rational(3852889961, 23592960),
                               Rational(330440097601, 13589544960)]
    from sympy import I, expand
    for sample in [(1, I, 0, 0, 0, 0, 0), (1, -1, I, -I, 0, 0, 0)]:
        eigenvalues = [2*sum(f*gamma_signs()[i-1]*(-1)**dot(i, t)
                             for i, f in enumerate(sample, 1)) for t in range(8)]
        assert sum(f*f for f in sample) == 0
        determinant = expand(prod(eigenvalues))
        density = expand(evaluate(total, sample))
        assert density == Rational(9, 64)*determinant
        print("null flux: kernel, determinant, density",
              eigenvalues.count(0), determinant, density)
    return solved


if __name__ == "__main__":
    with action(*sys.argv[1:]) as data:
        calculate(data)
