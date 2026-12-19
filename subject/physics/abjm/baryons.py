"""Conifold F-ideal, computed from derivatives of W over Q.

No simultaneous diagonalization, elimination of nilpotents or
generic-point sampling in the character calculation.
"""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement, permutations, product
from math import gcd, lcm


def signature(perm):
    return (-1) ** sum(x > y for j, y in enumerate(perm) for x in perm[:j])


def pack(vector):
    # Base 32, signed weights of absolute value <= 12. Addition is exact.
    return sum(x << (5 * i) for i, x in enumerate(vector))


def alternant(n):
    c = Counter()
    for perm in permutations(range(n)):
        c[tuple(sorted(x - i for i, x in enumerate(perm)))] += signature(perm)
    return c


def add_term(poly, word, value):
    total = poly.get(word, 0) + value
    if total:
        poly[word] = total
    else:
        poly.pop(word, None)


def reduce_row(row, basis):
    # Fraction-free over Q. Only zero/nonzero and span matter.
    while row:
        m = max(row)
        if m not in basis:
            break
        b = basis[m]
        g = gcd(b[m], row[m])
        v, w = b[m] // g, row[m] // g
        if v != 1:
            row = {i: v * x for i, x in row.items()}
        for i, x in b.items():
            add_term(row, i, -w * x)
    if row:
        sign = 1 if row[max(row)] > 0 else -1
        g = sign * gcd(*row.values())
        if g != 1:
            row = {i: x // g for i, x in row.items()}
    return row


class Fields:
    def __init__(self, n, m):
        self.n, self.m = n, m
        self.var = {}
        self.grade = {}
        # For B, (i,j) names the left and right colours, in that order.
        for s, i, j in product(range(4), range(n), range(m)):
            bit = 1 << (4 * len(self.var))
            self.var[s, i, j] = bit
            q = 1 if s < 2 else -1
            self.grade[bit] = pack(
                [int(s == a) for a in range(4)]
                + [q * (i == a) for a in range(n)]
                + [-q * (j == a) for a in range(m)]
            )
        self.generators = []
        # Differentiate both monomials in Tr(A1 B1 A2 B2 - A1 B2 A2 B1).
        dw = defaultdict(dict)
        for i, k, j, h in product(range(n), range(n), range(m), range(m)):
            for x, y, sign in ((2, 3, 1), (3, 2, -1)):
                word = (
                    self.var[0, i, j],
                    self.var[x, k, j],
                    self.var[1, k, h],
                    self.var[y, i, h],
                )
                for bit in word:
                    add_term(dw[bit], sum(word) - bit, sign)
        for row in dw.values():
            if row:
                grades = {self.degree(w) for w in row}
                assert len(grades) == 1
                self.generators.append((grades.pop(), row))

    def degree(self, word):
        return sum((word // bit % 16) * v for bit, v in self.grade.items())

    def relations(self, d, targets):
        basis = defaultdict(dict)
        rows = 0
        if d >= 3:
            for mon in combinations_with_replacement(self.grade, d - 3):
                w = sum(mon)
                g = sum(map(self.grade.get, mon))
                for shift, rel in self.generators:
                    if (key := g + shift) in targets:
                        rows += 1
                        row = reduce_row({k + w: v for k, v in rel.items()}, basis[key])
                        if row:
                            basis[key][max(row)] = row
        return basis, rows

    def half_ring(self, positive, bound):
        table = [Counter() for _ in range(bound + 1)]
        table[0][0] = 1
        for (s, _, _), var in self.var.items():
            if (s < 2) == positive:
                for d in range(1, bound + 1):
                    for w, c in table[d - 1].items():
                        table[d][w + self.grade[var]] += c
        return table

    def targets(self, d):
        # Extract the two determinant characters with one Weyl denominator each.
        n, m = self.n, self.m
        out = {}
        for charge in range(-d, d + 1, 2):
            if charge % lcm(n, m):
                continue
            a = (d + charge) // 2
            b = d - a
            for i, j in product(range(a + 1), range(b + 1)):
                counts = (i, a - i, j, b - j)
                for (left, sl), (right, sr) in product(
                    alternant(n).items(), alternant(m).items()
                ):
                    grade = pack(
                        counts
                        + tuple(charge // n + x for x in left)
                        + tuple(-charge // m + x for x in right)
                    )
                    assert grade not in out
                    out[grade] = counts, sl * sr
        return out

    def character(self, bound):
        assert 0 <= bound <= 12
        positive = self.half_ring(True, bound)
        negative = self.half_ring(False, bound)
        raw = Counter()
        result = Counter()
        nrows = rank = 0
        for d in range(bound + 1):
            targets = self.targets(d)
            if not targets:
                continue
            basis, rows = self.relations(d, targets)
            nrows += rows
            for w, (counts, sign) in targets.items():
                a = sum(counts[:2])
                small, large = sorted((positive[a], negative[d - a]), key=len)
                size = sum(v * large[w - k] for k, v in small.items())
                r = len(basis.get(w, {}))
                assert 0 <= r <= size
                raw[counts] += sign * size
                result[counts] += sign * (size - r)
                rank += r
        assert min(result.values()) >= 0 and min(raw.values()) >= 0
        expect = predictions(self.n, self.m, bound)
        assert result == expect, (result - expect, expect - result)
        print(
            f"({self.n},{self.m}) deg<={bound} refined weights {len(result)} rows {nrows} rank {rank} invariants {raw.total()} -> {result.total()}"
        )
        charge = Counter()
        for (i, j, k, h), c in result.items():
            if c:
                charge[i + j - k - h] += c
        print("  by total charge", dict(sorted(charge.items())))


def predictions(n, m, bound):
    out = Counter()
    r = min(n, m)
    for b in range(-(bound // r), bound // r + 1):
        if b and n != m:
            continue
        singles = []
        for d in range(abs(b), bound + 1, 2):
            a = (d + b) // 2
            for i, j in product(range(a + 1), range(d - a + 1)):
                singles.append((i, a - i, j, d - a - j))

        def extend(start, left, counts):
            if not left:
                out[counts] += 1
                return
            for i in range(start, len(singles)):
                if sum(singles[i]) + sum(counts) > bound:
                    break
                extend(i, left - 1, tuple(x + y for x, y in zip(counts, singles[i])))

        extend(0, r, (0, 0, 0, 0))
    if n != m and r % abs(n - m) == 0:
        step = lcm(n, m)
        for degree in range(step, bound + 1, step):
            assert degree % 2 == 0
            for reverse in (False, True):
                t = (degree // 2, degree // 2, 0, 0)
                out[t[::-1] if reverse else t] += 1
    return out


def determinant(matrix, limit=0):
    """Column-subset expansion. Upper limit on B letters, if requested."""
    n = len(matrix)
    assert all(len(row) == n for row in matrix)
    states = {0: {0: 1}}
    for row in matrix:
        nxt = defaultdict(dict)
        for mask, partial in states.items():
            for j, polynomial in enumerate(row):
                if mask >> j & 1 or not polynomial:
                    continue
                dst = nxt[mask | 1 << j]
                sign = (-1) ** ((mask >> (j + 1)).bit_count())
                for m, x in partial.items():
                    for w, v in polynomial.items():
                        if not limit or (m + w) // limit <= 2:
                            add_term(dst, m + w, sign * x * v)
        states = nxt
    return states.get((1 << n) - 1, {})


def lifted(fields, pencil, quadratic_in_b=False):
    n, m = fields.n, fields.m
    matrix = []
    for row in pencil:
        for i in range(n):
            horizontal = []
            for entry in row:
                for j in range(m):
                    value = {}
                    for path, c in entry.items():
                        if len(path) == 1:
                            add_term(value, fields.var[path[0], i, j], c)
                        else:
                            x, y, z = path
                            for k, h in product(range(n), range(m)):
                                word = (
                                    fields.var[x, i, h]
                                    + fields.var[y, k, h]
                                    + fields.var[z, k, j]
                                )
                                add_term(value, word, c)
                    horizontal.append(value)
            matrix.append(horizontal)
    if quadratic_in_b:
        # Introduce an extra high digit counting B insertions.
        digit = 1 << (4 * len(fields.var))
        threshold = fields.var[2, 0, 0]
        matrix = [
            [{w + digit * (w >= threshold): c for w, c in p.items()} for p in row]
            for row in matrix
        ]
        return {
            w - 2 * digit: c
            for w, c in determinant(matrix, digit).items()
            if w >= 2 * digit
        }
    return determinant(matrix)


def companion(pencil):
    b = len(pencil)
    scalar = [
        [
            {sum(1 << (4 * s) for s in path): v for path, v in entry.items()}
            for entry in row
        ]
        for row in pencil
    ]
    assert all(
        len(poly) == len(entry)
        for row, original in zip(scalar, pencil, strict=True)
        for poly, entry in zip(row, original, strict=True)
    )
    result = [[{} for _ in range(b)] for _ in range(b)]
    for i in range(b - 1):
        result[i][i] = {(1,): 1}
        result[i][i + 1] = {(0,): -1}
    for w, c in determinant(scalar).items():
        j = max(0, b - 1 - w % 16)
        left = w - (b - 1 - j) - 16 * j
        letters = [s for s in range(4) for _ in range(left >> (4 * s) & 15)]
        if len(letters) == 3:
            letters[1], letters[2] = letters[2], letters[1]
        add_term(result[-1][j], tuple(letters), c)
    return result


def membership(fields, poly, degree, name):
    """Generate only products of dW with the required four species counts."""
    assert poly
    target = defaultdict(dict)
    for w, v in poly.items():
        target[fields.degree(w)][w] = v
    variables = [[w for (a, _, _), w in fields.var.items() if a == s] for s in range(4)]
    rows = rank = 0
    for key, terms in target.items():
        basis = {}
        for shift, rel in fields.generators:
            diff = key - shift
            counts = [diff >> (5 * s) & 31 for s in range(4)]
            if sum(counts) != degree - 3:
                continue
            for parts in product(
                *(
                    combinations_with_replacement(v, h)
                    for v, h in zip(variables, counts, strict=True)
                )
            ):
                if sum(fields.grade[w] for group in parts for w in group) != diff:
                    continue
                word = sum(sum(group) for group in parts)
                row = reduce_row({w + word: v for w, v in rel.items()}, basis)
                rows += 1
                if row:
                    basis[max(row)] = row
        assert not reduce_row(terms.copy(), basis), name
        rank += len(basis)
    print(
        name,
        "degree",
        degree,
        "terms before F",
        len(poly),
        "ideal rows",
        rows,
        "rank",
        rank,
        "remainder 0",
    )


def test_polynomials():
    a = {(0,): 1}
    b = {(1,): 1}
    c = {(0, 2, 1): 1}
    d = {(1, 3, 1): 1}
    tests = [
        (2, [[a, b], [c, d]], False),
        (2, [[a, b, {}], [{}, a, b], [c, d, c]], False),
        (3, [[a, b], [{(0, 2, 0): 1}, {**a, (1, 2, 0): 2}]], True),
        (2, [[a, b], [{(0, 2, 0): 1}, {(1, 2, 0): 1}]], False),
    ]
    for j, (n, p, two) in enumerate(tests):
        f = Fields(n, n)
        raw = lifted(f, p, two)
        norm = lifted(f, companion(p), two)
        if j == 3:
            assert not norm
        else:
            assert norm
        for w, v in norm.items():
            add_term(raw, w, -v)
        membership(
            f, raw, n * len(p) + (4 if two else 2 * n), f"r={n} B={len(p)} test {j + 1}"
        )
    f = Fields(2, 3)
    delta = lifted(f, [[a, {}], [b, a], [{}, b]])
    assert delta
    dressed = {}
    for w, v in delta.items():
        for i, j in product(range(2), range(3)):
            add_term(dressed, w + f.var[0, i, j] + f.var[2, i, j], v)
    membership(f, dressed, 8, "rectangular determinant times meson")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires Python assertions")
    for n, r, d in [(2, 2, 8), (3, 3, 6), (1, 2, 8), (2, 3, 6), (1, 3, 8), (2, 4, 6)]:
        Fields(n, r).character(d)
    test_polynomials()
