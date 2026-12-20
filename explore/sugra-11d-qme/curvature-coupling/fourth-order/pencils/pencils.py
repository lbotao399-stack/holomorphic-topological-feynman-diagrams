"""The two regular first-jet strata in relative degree seventeen."""

from collections import defaultdict
from itertools import combinations, combinations_with_replacement, product

P = 1009


def planar(total):
    letters = [(h, i) for h in range(3, total + 3) for i in range(h + 1)]
    pieces = defaultdict(list)

    def build(start, left, word, charge):
        if left == 0 and len(word) >= 4 and 0 <= charge <= 3:
            pieces[len(word), charge].append(word)
        for j in range(start, len(letters)):
            h, i = letters[j]
            if h - 2 > left or left < (4 - len(word)) * (h - 2):
                break
            build(j + 1, left - h + 2, word + (letters[j],), charge + h - 2 * i)

    build(0, total, (), 0)
    return pieces


def lower(word):
    for u, (h, i) in enumerate(word):
        z = h, i + 1
        if i < h and (u == len(word) - 1 or word[u + 1] != z):
            yield word[:u] + (z,) + word[u + 1 :], h - i


def bracket(word):
    for i, j in combinations(range(len(word)), 2):
        (h, a), (k, b) = word[i], word[j]
        c = h * b - k * a
        if c:
            t = h + k - 2, a + b - 1
            v = word[:i] + word[i + 1 : j] + word[j + 1 :]
            if t in v:
                continue
            u = sum(z < t for z in v)
            yield v[:u] + (t,) + v[u:], (-1) ** (i + j + u) * c


class Span:
    def __init__(self, words):
        self.index = {v: i for i, v in enumerate(words)}
        self.pivots = {}

    def add(self, terms):
        d = defaultdict(int)
        for w, c in terms:
            d[self.index[w]] += c
        while d:
            i = min(d)
            c = d.pop(i) % P
            if c == 0:
                continue
            if i in self.pivots:
                for j, a in self.pivots[i].items():
                    d[j] -= c * a
            else:
                inv = pow(c, -1, P)
                self.pivots[i] = {j: (a * inv) % P for j, a in d.items() if a % P}
                return True
        return False


def dimension_and_incoming(pieces, n, t, quotient):
    span = Span(pieces[n, t])
    if quotient:
        for word in pieces[n, t + 2]:
            assert span.add(lower(word))
    dimension = len(pieces[n, t]) - len(span.pivots)
    rank = sum(span.add(bracket(word)) for word in pieces[n + 1, t])
    return dimension, rank


def cases():
    for b in range(3):
        for j in range(3 - b):
            for k in range(b + 1):
                for a in range(3 * (b + j), 7):
                    for h in range(5):
                        for n in range(22):
                            r = 17 + 2 * b - k - n - h
                            if r < max(n, 2 * n - 4) or bool(n) != bool(r):
                                continue
                            e = 13 - 2 * b - 3 * j + a - 2 * r + n
                            if e < max(h, 3 * h - 2) or (e - h) % 2:
                                continue
                            if (r + a + j + k) % 2:
                                continue
                            yield b, j, k, a, h, n, r, e


def resonance():
    lam = 1, 2, -3

    def fields(d):
        return [
            (word, j)
            for word in combinations_with_replacement(range(3), d)
            for j in range(3)
            if sum(lam[i] for i in word) == lam[j]
        ]

    assert fields(2) == [((0, 0), 1)]
    assert fields(3) == [((1, 1, 2), 0)]
    print("exceptional fields", fields(2), fields(3))
    # The height-three bracket has trace-free diagonal (2,-2,0).
    assert 2 * lam[1] + 2 * lam[0] != 0


def common():
    open_cases = []
    for n in range(4):
        for ks in combinations(range(1, 6), n):
            if sum(ks) != 5:
                continue
            for b, j in product(range(9), range(2)):
                d = 30 - 2 * b - 3 * j - sum(4 * k - 3 for k in ks)
                if d >= 14:
                    open_cases.append((d, ks, b, j))
    assert open_cases == [
        (16, (1, 4), 0, 0),
        (14, (1, 4), 1, 0),
        (16, (2, 3), 0, 0),
        (14, (2, 3), 1, 0),
    ]
    assert all(
        (-1) ** sum(k + 1 for k in ks) == -1 for d, ks, b, j in open_cases if d == 16
    )
    print("common-factor candidates", open_cases)


def main():
    common()
    terms = list(cases())
    assert len(terms) == 31
    print("traceless candidates", len(terms))
    small = [t for t in terms if t[5] <= 5]
    assert small == [
        (0, 0, 0, 5, 1, 5, 11, 1),
        (0, 0, 0, 6, 0, 5, 12, 0),
        (0, 0, 0, 6, 2, 5, 10, 4),
    ]
    print("length five", small)
    pairs = sorted({(t[5], t[6]) for t in terms})
    print("positive planar length weight charge quotient dimension and both ranks")
    for r in sorted({r for n, r in pairs}):
        data = planar(r)
        for n, v in pairs:
            if v != r or (n, r) == (5, 10):
                continue
            t = r % 2
            quotient = n == 5
            dim, inc = dimension_and_incoming(data, n, t, quotient)
            _, out = dimension_and_incoming(data, n - 1, t, quotient)
            print(n, r, t, int(quotient), dim, inc, out)
            assert dim == inc + out
    resonance()


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions.")
    main()
