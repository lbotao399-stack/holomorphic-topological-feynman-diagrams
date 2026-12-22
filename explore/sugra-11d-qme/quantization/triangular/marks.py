"""Relative planar Hamiltonian chains with zero or one marked Hamiltonian."""

from collections import defaultdict
from itertools import combinations


def words(total, marks=0, max_charge=3):
    """Ordered jets. Mark j>0 ranges through all planar Hamiltonians, with arbitrary translations."""
    pieces = defaultdict(list)
    positive = [(0, h, i) for h in range(1, total + marks + 1) for i in range(h + 3)]

    def push(word, left, charge, j):
        if j <= marks:
            for h in range(-1, left + marks - j + 1):
                for i in range(h + 3):
                    push(word + ((j, h, i),), left - h, charge + h + 2 - 2 * i, j + 1)
            return
        if not left and 0 <= charge <= max_charge:
            pieces[len(word), charge].append(word)

    def append(word, left, charge, first):
        if marks or not left:
            push(word, left, charge, 1)
        for k in range(first, len(positive)):
            _, h, i = positive[k]
            if h > left + marks:
                break
            append(word + (positive[k],), left - h, charge + h + 2 - 2 * i, k + 1)

    append((), total, 0, 0)
    return pieces


def lower(word):
    for k, (m, h, i) in enumerate(word):
        new = m, h, i + 1
        if i < h + 2 and (k == len(word) - 1 or word[k + 1] != new):
            yield word[:k] + (new,) + word[k + 1 :], h + 2 - i


def bracket(word):
    for j, k in combinations(range(len(word)), 2):
        a, h, i = word[j]
        b, t, l = word[k]
        if a and b:
            continue
        c = (h + 2) * l - (t + 2) * i
        if not c:
            continue
        z = (a + b, h + t, i + l - 1)
        v = word[:j] + word[j + 1 : k] + word[k + 1 :]
        if z in v:
            continue
        pos = sum(y < z for y in v)
        yield v[:pos] + (z,) + v[pos:], (-1) ** (j + k + pos) * c


class Span:
    def __init__(self, words, P):
        self.idx = {v: k for k, v in enumerate(words)}
        self.piv = {}
        self.P = P

    def add(self, v):
        d = defaultdict(int)
        for w, c in v:
            d[self.idx[w]] += c
        while d:
            i = min(d)
            c = d.pop(i) % self.P
            if c == 0:
                continue
            if i in self.piv:
                for j, a in self.piv[i].items():
                    d[j] -= c * a
            else:
                inv = pow(c, -1, self.P)
                self.piv[i] = {
                    j: (v * inv) % self.P for j, v in d.items() if v % self.P
                }
                return True
        return False


def ranks(total, t, marks=0, P=1009):
    out = {}
    V = words(total, marks, max_charge=t + 2)
    for q in range(total + 2 * marks + 1):
        span = Span(V[q, t], P)
        for word in V[q, t + 2]:
            assert span.add(lower(word))
        dim = len(V[q, t]) - len(span.piv)
        rank = sum(span.add(bracket(w)) for w in V[q + 1, t])
        if dim:
            out[q] = (dim, rank)
    return [
        (q, d, i, out.get(q - 1, (0, 0))[1], d - i - out.get(q - 1, (0, 0))[1])
        for q, (d, i) in out.items()
    ]


def stream_test(P=1009):
    # Dual of the curl of a scalar, (−D_y S,D_x S).
    C = words(7, 1)
    S = words(6, 1)
    q = 4

    def variation(word):
        for i, (k, h, s) in enumerate(word):
            if s < h + 2 and (h > 1 or (k and h > -1)):
                t = (k, h - 1, s)
                other = word[:i] + word[i + 1 :]
                if t not in other:
                    shift = sum(v < t for v in other)
                    yield tuple(sorted(other + (t,))), (-1) ** (i + shift) * (h + 2 - s)

    c = C[q - 1, 1]
    s = S[q, 0]
    space = Span([(0, k) for k in c] + [(1, k) for k in s], P)
    for word in C[q - 1, 3]:
        assert space.add(((0, k), v) for k, v in lower(word))
    for word in S[q, 2]:
        assert space.add(((1, k), v) for k, v in lower(word))
    for word in S[q + 1, 0]:
        space.add(((1, k), v) for k, v in bracket(word))
    prior = len(space.piv)
    for word in C[q, 1]:
        col = [((0, k), v) for k, v in bracket(word)] + [
            ((1, k), v) for k, v in variation(word)
        ]
        space.add(col)
    return len(space.piv) - prior


def verify(P):
    for m in (0, 1):
        for r in (6, 7, 8):
            t = r % 2
            table = ranks(r, t, m, P)
            observed = {(q, k) for q, d, inc, out, k in table if k}
            assert observed == ({(4, 1)} if m == 1 and r in (6, 7) else set())
            print("marks", m, "weight", r, "q, dim, incoming, outgoing, bound", *table)
    assert stream_test(P) == 17
    print("prime", P, "rank with planar curl", 17)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use assertions.")
    for prime in (251, 1009):
        verify(prime)
