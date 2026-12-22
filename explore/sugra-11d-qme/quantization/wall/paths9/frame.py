"""Two- and four-letter comparison on a simple three-dimensional factor.

Rank lower bounds use the prime 1009. The two computations are on ordinary
multilinear labels, before the positive odd jets are substituted.
"""

from collections import defaultdict
from functools import cache
from heapq import heappop, heappush
from itertools import combinations, permutations
from math import comb, factorial


class Matrix:
    """Sparse elimination with row and column degrees as pivot heuristics."""

    prime = 1009

    def __init__(self):
        self.rows = []
        self.heap = []
        self.columns = defaultdict(set)

    def insert(self, v):
        i = len(self.rows)
        v = {k: z % self.prime for k, z in v.items() if z % self.prime}
        for k in v:
            self.columns[k].add(i)
        self.rows.append(v)
        if v:
            heappush(self.heap, (len(v), i))

    def rank(self):
        pivots = 0
        while self.heap:
            length, i = heappop(self.heap)
            row = self.rows[i]
            if not row or len(row) != length:
                continue
            k = min(row, key=lambda x: (len(self.columns[x]), x))
            z = pow(row[k], -1, self.prime)
            coeff = [(j, x * z % self.prime) for j, x in row.items()]
            for j in row:
                self.columns[j].remove(i)
            self.rows[i] = None
            pivots += 1
            for b in list(self.columns[k]):
                v = self.rows[b]
                z = v[k]
                for j, x in coeff:
                    c = (v.get(j, 0) - z * x) % self.prime
                    if c:
                        if j not in v:
                            self.columns[j].add(b)
                        v[j] = c
                    else:
                        self.columns[j].remove(b)
                        del v[j]
                if v:
                    heappush(self.heap, (len(v), b))
        return pivots


@cache
def lie(s):
    """Right-normed commutator of a tuple of ordinary labels."""
    if len(s) == 1:
        return {s: 1}
    return {
        t: a * sign
        for u, a in lie(s[1:]).items()
        for t, sign in ((s[:1] + u, 1), (u + s[:1], -1))
    }


def four_words(labels):
    """Unordered partitions with a Lie basis on each block, ordered by minima."""
    for s in permutations(labels):
        ends = [i for i, x in enumerate(s) if x == min(s[i:])]
        if len(ends) == 4:
            i, j, k, _ = ends
            yield s[: i + 1], s[i + 1 : j + 1], s[j + 1 : k + 1], s[k + 1 :]


def pairing(x, y, z, w):
    return tuple(sorted((tuple(sorted((x, y))), tuple(sorted((z, w))))))


def coords(words):
    a, b, c, d = words
    yield pairing(a, b, c, d)
    yield pairing(a, c, b, d)


@cache
def adjoint(word):
    """Transpose of the single-letter adjoint on the fixed-last-letter basis."""
    if len(word) < 2:
        return ()
    out = []
    for i, s, sign in ((word[0], word[1:], 1), (word[-1], word[:-1], -1)):
        last = min(s)
        for t in permutations([x for x in s if x != last]):
            v = t + (last,)
            m = lie(v).get(s, 0)
            if m:
                out.append((i, v, sign * m))
    return out


def action(n):
    columns = {}
    for i in range(n):
        for words in four_words([j for j in range(n) if j != i]):
            for u in coords(words):
                columns[i, u] = len(columns)
    m = Matrix()
    for words in four_words(range(n)):
        for u in coords(words):
            row = defaultdict(int)
            for b in words:
                for i, v, z in adjoint(b):
                    new = [v if x == b else x for pair in u for x in pair]
                    p = pairing(*new)
                    if (i, p) in columns:
                        row[columns[i, p]] += z
                    else:
                        # Coordinates at the three matchings sum to zero.
                        for t in coords(sorted(new, key=min)):
                            row[columns[i, t]] -= z
            m.insert(row)
    r = m.rank()
    print("action", n, "domain", len(columns), "target", len(m.rows), "rank", r)
    assert r == len(columns)
    return len(m.rows) - r


@cache
def trace(*words):
    """Selected coefficients of cyclic words in the associative algebra."""
    first, last = sorted(sum(words, ()))[:2]
    terms = {(): 1}
    for word in words:
        terms = {u + v: a * b for u, a in terms.items() for v, b in lie(word).items()}
    out = defaultdict(int)
    for t, z in terms.items():
        i = t.index(first)
        if t[i - 1] == last:
            out[t[i:] + t[:i]] += z
    return out


def relation(a, b, c, d):
    row = defaultdict(int)
    for x, y, z in ((c, d, 1), (d, c, -1)):
        for k, s in trace(a, x).items():
            for l, t in trace(b, y).items():
                row[tuple(sorted((k, l)))] += z * s * t
        for u, v, h in ((a, b, -1), (b, a, 1)):
            for k, s in trace(u, v, x, y).items():
                row[k,] += z * h * s
    return row


def test_relations(n, dimension):
    m = Matrix()
    # Select a subfamily by taking the first word to be the singleton 0.
    for s in permutations(range(1, n)):
        for i, j in combinations(range(1, n - 1), 2):
            a, b, c = s[:i], s[i:j], s[j:]
            if min(a) != a[-1] or min(b) != b[-1] or min(c) != c[-1]:
                continue
            if b[-1] < min(c[-1], a[-1]):
                m.insert(relation((0,), a, b, c))
    r = m.rank()
    print("relation", n, "tests", len(m.rows), "dimension", dimension, "rank", r)
    assert r == dimension
    f = factorial(n - 2) + sum(
        comb(n, i) * factorial(i - 2) * factorial(n - i - 2)
        for i in range(2, n - 1)
    ) // 2
    print("cyclic source", f, "quotient", f - r)
    assert f - r == {4: 3, 5: 6, 6: 14, 7: 36}[n]


if __name__ == "__main__":
    dimensions = {4: 2}
    for n in range(5, 9):
        dimensions[n] = action(n)
    for n in range(4, 8):
        test_relations(n, dimensions[n])
