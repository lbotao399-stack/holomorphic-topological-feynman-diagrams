"""Eliminate every direct dipole reading using only finite signed rescaling identities."""

from collections import Counter, defaultdict
from math import comb, prod
from flint import fmpq as Q


def rising(x, n):
    return prod(range(x, x + n))


def replace(word, edge, direction, picks):
    """Replace selected off-row and off-column occurrences by crossings."""
    rest = Counter(word)
    for (f, a), count in picks.items():
        rest[f, a] -= count
        rest[f, direction] += count
        rest[edge, a] += count
    return tuple(sorted(rest.elements()))


def histogram(bounds, limit):
    """All bounded multiplicities with total at most limit, including zero."""
    current = [0] * len(bounds)
    used = 0
    while True:
        yield tuple(current)
        for j in range(len(bounds) - 1, -1, -1):
            if current[j] < bounds[j] and used < limit:
                current[j] += 1
                used += 1
                break
            used -= current[j]
            current[j] = 0
        else:
            return


def eliminate(n, H, word, dipole, *, single=False):
    """Remove one or all copies at one marked slot. Keys are sorted slot tuples."""
    e, a = dipole
    m = word.count(dipole)
    if not m:
        return {word: Q(1)}
    if single:
        m = 1
    entries = list(word)
    if single:
        entries.remove(dipole)
    else:
        entries = [k for k in entries if k != dipole]
    r = sum(f == e for f, b in entries)
    c = sum(b == a for f, b in entries)
    p = n + H + r + c - entries.count(dipole)
    u = H + r
    off = Counter((f, b) for f, b in entries if f != e and b != a)
    if single:
        ans = defaultdict(Q)
        ans[tuple(entries)] += Q(u, p)
        for k, h in off.items():
            ans[replace(entries, e, a, {k: 1})] -= Q(h, p)
        return dict(ans)
    ans = defaultdict(Q)
    for counts in histogram(list(off.values()), m):
        j = sum(counts)
        ways = prod(comb(t, s) for t, s in zip(off.values(), counts))
        coefficient = Q(
            (-1) ** j * rising(m - j + 1, j) * rising(u + j, m - j),
            rising(p + j - 1, j) * rising(p + 2 * j, m - j),
        )
        key = replace(entries, e, a, dict(zip(off, counts)))
        ans[key] += ways * coefficient
    return {key: v for key, v in ans.items() if v}


class Reducer:
    """Reusable exact linear map on monomials of original current entries.

    dipoles lists distinct (edge, source direction) pairs in the desired order.
    The caller supplies a graph for which each specified component is a unit
    source at the tail and a unit sink at the head of the corresponding edge.
    """

    def __init__(self, n, H, dipoles, *, single=False):
        dipoles = tuple(map(tuple, dipoles))
        if (
            n < 1
            or H < 1
            or len({e for e, a in dipoles}) != len(dipoles)
            or len({a for e, a in dipoles}) != len(dipoles)
        ):
            raise ValueError("Distinct dipole edges and directions required")
        if any(e < 0 or e > n * H or a < 0 or a >= H for e, a in dipoles):
            raise ValueError("Dipole outside the current matrix")
        self.n = n
        self.H = H
        self.order = dipoles
        self.single = single
        self.memo = {}

    def _reduce(self, word):
        if word in self.memo:
            return self.memo[word]
        pivot = next((k for k in self.order if k in word), None)
        if pivot is None:
            return {word: Q(1)}
        ans = defaultdict(Q)
        for rest, c in eliminate(
            self.n, self.H, word, pivot, single=self.single
        ).items():
            for monomial, q in self._reduce(rest).items():
                ans[monomial] += c * q
        self.memo[word] = {k: c for k, c in ans.items() if c}
        return self.memo[word]

    def __call__(self, word):
        word = tuple(sorted(tuple(slot) for slot in word))
        if any(e < 0 or e > self.n * self.H or a < 0 or a >= self.H for e, a in word):
            raise ValueError("Entry outside the current matrix")
        return self._reduce(word).copy()
