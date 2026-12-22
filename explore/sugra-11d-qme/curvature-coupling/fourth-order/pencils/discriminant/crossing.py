"""Construct the unmixed h=2 lift over Q and check it at generic P.

Each output key lists the factors of a monomial, sorted by index.
0..3  pure cubic Hamiltonian coordinate, 4..6  coefficient of z*w^2,
7..11 pure quartic potential, 12..13 coefficient of z*w, 14..15 dz
wedged with dy,dt, and 16..19 the pure cubic potential. Indices in
each block increase with t exponent. The implicit dy wedge dt exponent
is two minus the number of indices 14 and 15. See CROSSING.md.
"""

from fractions import Fraction
from functools import lru_cache
from math import comb, factorial


def add(target, vector, multiplier):
    for key, value in vector.items():
        new = target.get(key, 0) + value * multiplier
        if new:
            target[key] = new
        elif key in target:
            del target[key]


def insert(vector, rows, expansion):
    while vector:
        key = min(vector)
        if key not in rows:
            factor = Fraction(1, vector[key])
            row, change = {}, {}
            add(row, vector, factor)
            add(change, expansion, factor)
            rows[key] = row, change
            return True
        factor = -vector[key]
        add(vector, rows[key][0], factor)
        add(expansion, rows[key][1], factor)
    return False


def falling(n, k):
    return factorial(n) // factorial(n - k) if n >= k else 0


@lru_cache(None)
def coefficient(d, i, e, j, r):
    return sum((-1) ** u * comb(r, u)
               * falling(d - i, r - u) * falling(i, u)
               * falling(e - j, u) * falling(j, r - u)
               for u in range(r + 1))


def transvectant(d, left, e, right, r):
    result = {}
    for (i, x), a in left.items():
        for (j, y), b in right.items():
            value = a * b * coefficient(d, i, e, j, r)
            if value:
                key = i + j - r, tuple(sorted(x + y))
                result[key] = result.get(key, 0) + value
    return {k: v for k, v in result.items() if v}


def binary_form(start, degree):
    return {(i, (start + i,)): 1 for i in range(degree + 1)}


def letters(shape, generic):
    n, r, l, a = shape
    cubic = binary_form(16, 3) if generic else {(0, ()): 1, (3, ()): 1}
    beta = {(0, (15,)): 1, (1, (14,)): -1}
    return ([(3, cubic)] * n + [(3, binary_form(0, 3))]
            + [(1, beta)] * r + [(1, binary_form(12, 1))] * l
            + [(2, binary_form(4, 2))] * a + [(4, binary_form(7, 4))] * l)


def candidates(shape):
    # Select independent covariants at P = y^3 + t^3 for speed. Retain
    # the sequence of contraction orders for the unspecialized replay.
    factors = letters(shape, False)
    current = [(0, {(0, ()): 1}, ())]
    for position, (e, right) in enumerate(factors):
        bound = sum(n for n, _ in factors[position + 1:])
        previous, current, pivots = current, [], {}
        for d, left, path in previous:
            for r in range(min(d, e) + 1):
                degree = d + e - 2 * r
                if degree > bound:
                    continue
                result = transvectant(d, left, e, right, r)
                if result and insert(dict(result), pivots.setdefault(degree, {}), {}):
                    current.append((degree, result, path + (r,)))
    for degree, result, path in current:
        assert degree == 0
        yield path, {word: value for (_, word), value in result.items()}


def expand(shape, path):
    degree, poly = 0, {(0, ()): 1}
    for (e, right), r in zip(letters(shape, True), path):
        poly = transvectant(degree, poly, e, right, r)
        degree += e - 2 * r
    assert degree == 0
    return {word: value for (_, word), value in poly.items()}


def differential(poly, generic):
    # The second vertical argument is zy,zt (indices -2,-1) or cubic.
    out = {}
    for word, value in poly.items():
        first, factors = word[0], word[1:]
        assert 0 <= first <= 3

        def emit(second, multiplier, rest, cubic_index=None):
            if second == first or not multiplier:
                return
            if cubic_index is not None:
                if generic:
                    rest += (16 + cubic_index,)
                elif cubic_index not in (0, 3):
                    return
            key = min(first, second), max(first, second), tuple(sorted(rest))
            sign = 1 if second < first else -1
            out[key] = out.get(key, 0) + sign * multiplier * value

        # Lie derivative on the two-form factors.
        alpha = 2 - sum(a in (14, 15) for a in factors)
        for i in range(2):
            emit(i - 2, alpha, factors + (14 + i,))
        for pos, label in enumerate(factors):
            rem = factors[:pos] + factors[pos + 1:]
            if 4 <= label <= 6:
                i = label - 4
                # Variation of the mixed quadratic by zy,zt and cubics.
                emit(-2, i + 1, rem, i + 1)
                emit(-1, i - 3, rem, i)
                emit(i + 1, -i - 1, rem + (12,))
                emit(i, 3 - i, rem + (13,))
            if 7 <= label <= 11:
                # Variation of the pure quartic by cubics.
                for j in range(4):
                    v = label - 7 + 1 - j
                    if 0 <= v <= 3:
                        emit(j, 3 * (v - j), rem, v)
    return {k: v for k, v in out.items() if v}


def solve():
    rows, paths = {}, []
    shapes = [(5, 2, 0, 2), (4, 2, 1, 1), (3, 2, 2, 0),
              (6, 1, 0, 1), (5, 1, 1, 0), (7, 0, 0, 0)]
    for shape, size in zip(shapes, (11, 45, 41, 4, 12, 1)):
        group = list(candidates(shape))
        assert len(group) == size
        print("shape", shape, "selected", size)
        for path, vector in group:
            expansion = {len(paths): 1}
            paths.append((shape, path))
            independent = insert(differential(vector, False), rows, expansion)
            if shape[1] == 0:
                assert not independent and vector[(0,)] == vector[(3,)] != 0
                # -Disc(P) dDisc(P)[U]/4 at y^3+t^3 has U_0 coefficient -729/2.
                factor = Fraction(-729, 2 * vector[(0,)])
                print("columns", len(paths), "rank at y^3+t^3", len(rows))
                return {paths[i]: factor * value for i, value in expansion.items()}
    raise AssertionError("missing leading term")


def build():
    solution = solve()
    full = {}
    for (shape, path), value in solution.items():
        add(full, expand(shape, path), value)
    print("selected paths", len(solution), "generic monomials", len(full))
    return full


def check_leading(full):
    # Differentiate the expanded square and divide by -8.
    disc = {(1, 1, 2, 2): 1, (0, 2, 2, 2): -4, (1, 1, 1, 3): -4,
            (0, 0, 3, 3): -27, (0, 1, 2, 3): 18}
    expected = {}
    for u, a in disc.items():
        for v, b in disc.items():
            word = u + v
            for i, index in enumerate(word):
                rest = sorted(word[:i] + word[i + 1:])
                key = (index,) + tuple(j + 16 for j in rest)
                add(expected, {key: a * b}, Fraction(-1, 8))
    leading = {k: v for k, v in full.items() if all(i >= 16 for i in k[1:])}
    assert leading == expected
    print("leading monomials", len(leading), "polarized discriminant square checked")


def check_invariance(full):
    # The shear y d_t sends beta_t to beta_y. On binary coefficients
    # it raises the t index with multiplier minus the resulting index.
    out = {}
    for word, value in full.items():
        for i, key in enumerate(word):
            if key in (3, 6, 11, 13, 14, 19):
                continue
            if key == 15:
                coeff, replacement = 1, 14
            else:
                start = max(n for n in (0, 4, 7, 12, 16) if n <= key)
                coeff, replacement = start - key - 1, key + 1
            target = tuple(sorted(word[:i] + (replacement,) + word[i + 1:]))
            add(out, {target: value}, coeff)
    assert not out
    print("generic shear zero over Q")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions.")
    cocycle = build()
    check_leading(cocycle)
    check_invariance(cocycle)
    assert not differential(cocycle, True)
    print("generic vertical differential zero over Q")
