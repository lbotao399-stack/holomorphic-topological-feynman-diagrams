"""Normal translations and a direct ordered triangle on all quadratic sources."""

from collections import Counter
from itertools import combinations_with_replacement, product
import json

# Slots are bitmasks of normal exterior letters.
# 0=A, 1,2,4=gamma^i, 6,5,3=beta_i, 7=B=b/(ig).
A, B = 0, 7
G = (1, 2, 4)
P = (6, 5, 3)
axes = G + P + (B,)
states = (A,) + axes
parity = lambda a: 1 - a.bit_count() % 2
exterior = {a: 1 for a in states}
exterior.update({6: -1, 5: +1, 3: -1})
# The signs in C for increasing theta order.
col = range(3)
marks = [(x, y) for x, y in combinations_with_replacement(axes, 2) if x != y or not parity(x)]
assert len(marks) == 25


def left(i, x):
    return (-1) ** ((i - 1) & x).bit_count()


def translation(i, a):
    """Component of the odd transformation R_i on the letter a."""
    if a & i:
        return 0, 0
    b = a | i
    s = (-1) ** a.bit_count() * exterior[a] * exterior[b] * left(i, b)
    return s, b


def collect(p):
    return {k: m for k, m in p.items() if m}


def ordered(a, b, jet):
    # With a jet pair, both slots are holomorphic derivatives contracted by epsilon.
    if a == b and parity(a) != jet:
        return 0, (a, b)
    if states.index(a) <= states.index(b):
        return 1, (a, b)
    return (-1) ** (jet + parity(a) * parity(b)), (b, a)


def term(z, a, b, jet):
    s, k = ordered(a, b, jet)
    return Counter({k: s * z})


def vary(i, terms, jet):
    out = Counter()
    for (a, b), z in terms.items():
        u, c = translation(i, a)
        v, d = translation(i, b)
        out.update(term(z * u, c, b, jet))
        out.update(term(z * v * (-1) ** parity(a), a, d, jet))
    return collect(out)


def target(a, b):
    q = Counter()
    if (a, b) == (B, B):
        q.update(term(2, A, B, 1))
        for g, p in zip(G, P):
            q.update(term(2, g, p, 1))
    for n in range(3):
        j, k = (n + 1) % 3, (n + 2) % 3
        if (a, b) == (G[n], P[n]):
            q.update(term(-1, A, A, 1))
        if (a, b) == (G[n], B):
            q.update(term(2, A, G[n], 1))
        if {a, b} == {P[j], P[k]}:
            q.update(term(2 if a == P[j] else -2, A, G[n], 1))
        if (a, b) == (P[n], B):
            q.update(term(2, A, P[n], 1))
            q.update(term(-2, G[j], G[k], 1))
    return collect(q)


def equivariance():
    # Delta has degree one on two components. Test the polarized contraction.
    def inverse(a, b):
        if (a ^ b) != 7:
            return 0
        return 1 if {a, b} == {A, B} else -1

    for i, a, b in product(G, states, states):
        x, c = translation(i, a)
        y, d = translation(i, b)
        # Action on a*b, contracting an ordered pair by left derivatives.
        assert x * inverse(c, b) + (-1) ** parity(a) * y * inverse(a, d) == 0
    for a, b in marks:
        for i in G:
            q = Counter(vary(i, target(a, b), 1))
            for word, z in vary(i, term(1, a, b, 0), 0).items():
                for key, d in target(*word).items():
                    q[key] += z * d
            assert not collect(q), (a, b, i, collect(q))
    return dict(mark_checks=3 * len(marks), pair_checks=3 * 8**2)


def cubic():
    # SU(2) has f_123=1. I/i = coefficient of theta_1 theta_2 theta_3
    # in C^1 C^2 C^3. The color at a slot is the slot index.
    terms = []
    for a, b, c in product(states, repeat=3):
        if a & b or b & c or a & c or (a | b | c) != 7:
            continue
        q = (a, b, c)
        sign = exterior[a] * exterior[b] * exterior[c]
        for j, x in enumerate(q):
            for y in q[:j]:
                sign *= (-1) ** (parity(y) * x.bit_count())
                for i in G:
                    if y & i:
                        sign *= left(i, x)
        terms.append((sign, tuple(zip(q, col))))
    assert len(terms) == 27
    return terms


def derivative(word, k):
    return (-1) ** (parity(word[k][0]) * sum(parity(a) for a, c in word[:k])), word[:k] + word[
        k + 1 :
    ]


def delta(words, i, j):
    # Apply derivative on the right endpoint first, then on the left.
    out = []
    for k, (a, c) in enumerate(words[i]):
        for l, (b, d) in enumerate(words[j]):
            if c != d or a ^ b != 7:
                continue
            w = list(words)
            y, w[j] = derivative(w[j], l)
            y *= (-1) ** (parity(b) * sum(parity(x) for r in w[:j] for x, z in r))
            x, w[i] = derivative(w[i], k)
            x *= (-1) ** (parity(a) * sum(parity(x) for r in w[:i] for x, z in r))
            sign = 1 if {a, b} == {A, B} else -1
            out.append((sign * x * y, w))
    return out


def triangle():
    interaction = cubic()
    counts = Counter()
    cut = Counter()
    for a, b in marks:
        raw = Counter()
        for (i, v), (j, w), c in product(interaction, interaction, col):
            source = ((a, c), (b, c))
            for x, r in delta([v, w, source], 1, 2):
                for y, s in delta(r, 0, 2):
                    for z, p in delta(s, 0, 1):
                        ((m, d),), ((n, e),), empty = p
                        assert not empty
                        counts[a, b] += 1
                        # Contract with the ordered two-jet determinant before
                        # collecting matrix letters. Distinct colors are kept.
                        t = i * j * x * y * z
                        raw[((m, d, 1), (n, e, 2))] += t
                        raw[((m, d, 2), (n, e, 1))] -= t

        def canon(tensor):
            q = Counter()
            for (x, y), z in tensor.items():
                if x <= y:
                    q[x, y] += z
                else:
                    q[y, x] += (-1) ** (parity(x[0]) * parity(y[0])) * z
            return collect(q)

        want = Counter()
        for (m, n), t in target(a, b).items():
            for c in col:
                want[((m, c, 1), (n, c, 2))] += 4 * t
                want[((m, c, 2), (n, c, 1))] -= 4 * t
        assert canon(raw) == canon(want), (a, b, canon(raw), canon(want))
        cut[a, b] = len(canon(raw))
    return dict(
        ordered_terms=sum(counts.values()),
        nonzero_marks=sum(n > 0 for n in cut.values()),
        jet_coefficients=sum(cut.values()),
    )


def lifted():
    # Koszul normal endomorphisms by direct integer matrix multiplication.
    import sympy as sp

    creators, contractions = {}, {}
    for i in G:
        e = sp.zeros(8)
        for a in states:
            if a & i == 0:
                e[a | i, a] = left(i, a)
        creators[i] = e
        contractions[i] = e.T

    def wedge(mask, ops):
        z = sp.eye(8)
        for i in G:
            if mask & i:
                z = z * ops[i]
        return z

    basis = {
        (a, b): wedge(a, contractions) * wedge(b, creators) for a, b in product(states, repeat=2)
    }
    flat = sp.Matrix.hstack(*(m.reshape(64, 1) for m in basis.values()))
    assert abs(flat.det()) == 1
    for (a, b), x in basis.items():
        sign = (-1) ** (a.bit_count() + b.bit_count())
        for i in G:
            # Normal translation acts only on the contraction indices.
            expect = left(i, a) * basis[a ^ i, b] if a & i else sp.zeros(8)
            assert creators[i] * x - sign * x * creators[i] == expect
            # Supercommutator with a contraction strictly lowers creator degree.
            expect = (-1) ** a.bit_count() * left(i, b) * basis[a, b ^ i] if b & i else sp.zeros(8)
            assert contractions[i] * x - sign * x * contractions[i] == expect
    return dict(koszul_basis=len(basis), odd_commutator_checks=2 * len(G) * len(basis))


if __name__ == "__main__":
    print(
        json.dumps(dict(lift=lifted(), translation=equivariance(), triangle=triangle()), indent=2)
    )
