"""Independent exterior coefficient and resolved Laurent trace of each mark."""

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
import json

# The letters are ordered by their exterior degree. The tuples put generators
# in the precise cyclic order of the field and functional derivative.
component = {'A': (1, ()), 'B': (1, (1, 2, 3))}
derivative = {'A': (1, (1, 2, 3)), 'B': (-1, ())}
for i, j, k in ((1, 2, 3), (2, 3, 1), (3, 1, 2)):
    component['g' + str(i)] = (1, (i,))
    component['b' + str(i)] = (-1, (j, k))
    derivative['g' + str(i)] = (-1, (j, k))
    derivative['b' + str(i)] = (-1, (i,))

letters = ('A', 'g1', 'g2', 'g3', 'b1', 'b2', 'b3', 'B')


def odd(a):
    return 1 - len(component[a][1]) % 2


def top(t):
    if sorted(t) != [1, 2, 3]:
        return 0
    return (-1)**sum(a > b for a, b in combinations(t, 2))


def evaluate(x, y):
    # Use the even functional derivatives BEFORE moving the fields.
    # The extra minus is the sign of the adjoint trace.
    sx, dx = derivative[x]
    sy, dy = derivative[y]
    out = Counter()
    for a, b in product(letters, repeat=2):
        sa, ta = component[a]
        sb, tb = component[b]
        z = -sa * sb * sx * sy * top(ta + tb + dx + dy)
        crossings = odd(a) * len(tb) + (odd(a) + odd(b)) * (len(dx) + len(dy))
        z *= (-1)**crossings
        if letters.index(a) > letters.index(b):
            z *= -(-1)**(odd(a)*odd(b))
            a, b = b, a
        if a != b or odd(a):
            out[f'P({a},{b})'] += z
    return {p: out[p] for p in sorted(out) if out[p]}


def rank(rows):
    pivots = {}
    for row in rows:
        r = {k: Fraction(z) for k, z in row.items()}
        while r:
            i = min(r)
            v = r[i]
            if i not in pivots:
                pivots[i] = {k: z/v for k, z in r.items()}
                break
            for k, z in pivots[i].items():
                r[k] = r.get(k, 0) - z*v
                if not r[k]:
                    del r[k]
    return len(pivots)


def table():
    rows = {f'{x} {y}': evaluate(x, y)
            for x, y in combinations_with_replacement(letters[1:], 2)
            if x != y or not odd(x)}
    assert len(rows) == 25 and sum(map(bool, rows.values())) == 13
    assert rank(rows.values()) == 8
    # The orientations appearing explicitly in the pinned examples.
    assert rows['g1 b1'] == {'P(A,A)': -1}
    assert rows['b1 b2'] == {'P(A,g3)': 2}
    return dict(rows=rows, rank=rank(rows.values()))


bits = (1, 2, 4)
subsets = range(8)


def sign(s, i):
    return (-1)**(s & (i-1)).bit_count()


def seq(s):
    return tuple(i for i in bits if s & i)


def operate(d, i, op):
    # Coordinates are matrix units |s><t| of the ACTUAL normal resolution.
    out = Counter()
    for (s, t), coeff in d.items():
        if not coeff:
            continue
        grade = (-1)**(s.bit_count()+t.bit_count())
        if op == 'left':
            if s & i:
                out[s ^ i, t] += sign(s, i)*coeff
        elif op == 'right':
            if not t & i:
                out[s, t | i] += grade*sign(t, i)*coeff
        else:
            assert op == 'translation'
            if not s & i:
                out[s | i, t] += sign(s, i)*coeff
            if t & i:
                out[s, t ^ i] -= grade*sign(t, i)*coeff
    return out


@lru_cache(None)
def mark(a, b, s, t):
    # Matrix unit taking the contraction monomial b to monomial a.
    d = {(s, t): 1}
    for i in seq(b):
        d = operate(d, i, 'translation')
    for i in bits:
        rem = operate(operate(d, i, 'translation'), i, 'left')
        for k, z in rem.items():
            d[k] = d.get(k, 0) - z
    for i in reversed(seq(a)):
        d = operate(d, i, 'left')
    return d


@lru_cache(None)
def disks(u, v, s, t):
    d = {(s, t): 1}
    for i in reversed(seq(v)):
        d = operate(d, i, 'right')
    for i in reversed(seq(u)):
        d = operate(d, i, 'left')
    return d


def exponents(a, b):
    return tuple(int(bool(a & i)) - int(bool(b & i)) for i in bits)


def normal():
    # Test the full Laurent polynomial in three INDEPENDENT eigenvalues.
    hits = 0
    for a, b, u, v in product(subsets, repeat=4):
        d = Counter()
        for s, t in product(subsets, repeat=2):
            for (l, r), w in disks(u, v, s, t).items():
                z = mark(a, b, l, r).get((s, t), 0)
                d[exponents(t, s)] += (-1)**(s.bit_count()+t.bit_count()) * w * z
        # Reduced graded right generator agrees with left multiplication.
        z = (-1)**a.bit_count()
        r = a
        for i in reversed(seq(u) + seq(v)):
            if r & i:
                z = 0
            z *= sign(r, i)
            r |= i
        if r != b:
            z = 0
        hits += bool(z)
        # The remaining r^a is canceled by compensating on the first factor.
        expected = {exponents(a, j): z*(-1)**j.bit_count() for j in subsets}
        assert all(d[k] == expected.get(k, 0) for k in d)
        assert all(d[k] == expected[k] for k in expected)
    return dict(laurent_equalities=8**4, nonzero_traces=hits)


if __name__ == '__main__':
    print(json.dumps(dict(pinned_superfield=table(), resolved_normal=normal()), indent=2))
