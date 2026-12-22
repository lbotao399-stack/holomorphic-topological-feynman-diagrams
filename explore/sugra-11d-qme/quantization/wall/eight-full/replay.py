"""Exact checks for the SO(16) colour average and the pair projector."""
from collections import Counter
from itertools import combinations, product
from math import comb, factorial
from fractions import Fraction

indices = tuple(range(8))
pairs = tuple(combinations(indices, 2))
triples = tuple(combinations(indices, 3))
standard = tuple(zip(indices[::2], indices[1::2]))


def matchings(left):
    if not left:
        yield ()
        return
    for j in left[1:]:
        for rest in matchings(tuple(i for i in left[1:] if i != j)):
            yield ((left[0], j),) + rest


def frame(root):
    # Doubled Euclidean coordinates -> weights on e_i +/- e_{i+1}.
    return tuple((root[i] + sign * root[j]) // 2
                 for i, j in standard for sign in (1, -1))


def supports(roots):
    out = Counter()
    for root in roots:
        w = frame(root)
        s = tuple(i for i, x in enumerate(w) if x != 0)
        assert sum(x*x for x in w) == 4
        if len(s) != 1:
            assert len(s) == 4 and all(abs(w[i]) == 1 for i in s)
            out[s] += 1
    assert set(out.values()) == {16}
    return set(out)


vector = set()
for i, j in pairs:
    for a, b in product((-2, 2), repeat=2):
        root = [0]*8
        root[i], root[j] = a, b
        vector.add(tuple(root))
half = {x for x in product((-1, 1), repeat=8) if sum(x) % 4 == 0}
exceptional = vector | half
assert len(vector) == 112 and len(exceptional) == 240
blocks = supports(exceptional)
assert len(blocks) == 14
assert supports(vector) == {tuple(sorted(i+j)) for i, j in combinations(standard, 2)}
assert all(sum(set(t) <= set(b) for b in blocks) == 1 for t in triples)
assert blocks == {s for s in combinations(indices, 4)
                  if s[0] ^ s[1] ^ s[2] ^ s[3] == 0}
print("roots / frame roots / four-factor supports", len(exceptional), 16, len(blocks))

# The 8 labels are three-bit vectors. Enumerate affine frame changes.
linear = []
for a, b, c in product(range(1, 8), repeat=3):
    col = [0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c]
    if len(set(col)) == 8:
        linear.append(col)
affine = [tuple(x ^ j for x in col) for col in linear for j in indices]
assert len(set(affine)) == 1344
assert len({tuple(g[i] for i in range(3)) for g in affine}) == 8*7*6
for g in affine:
    assert {tuple(sorted(g[i] for i in s)) for s in blocks} == blocks
print("affine permutations / ordered triple orbit", len(affine), 8*7*6)

for r in range(4):
    for s in combinations(indices, r):
        total, small = [sum(set(s) <= set(b) for b in domain)
                        for domain in (blocks, supports(vector))]
        incidence = sum(p in standard for p in combinations(s, 2))
        assert total == (14, 7, 3, 1)[r]
        assert small == (6, 3, 1+2*incidence, incidence)[r]
        rhs = (0, 0, 2, 1)[r] * (7*incidence - comb(r, 2))
        assert 7*small - 3*total == rhs
    print("support size / exceptional multiplicity", r, total)

# Incidence rows scaled by seven. Use a 28 by 28 Gram matrix to
# check the exact spectrum and the projector without floating point.
all_m = list(matchings(indices))
assert len(set(all_m)) == factorial(8)//(2**4*factorial(4)) == 105
rows = [[7*(p in m)-1 for p in pairs] for m in all_m]
assert all(sum(x for p, x in zip(pairs, row) if i in p) == 0
           for i in indices for row in rows)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


cols = list(zip(*rows))
gram = [[dot(a, b) for b in cols] for a in cols]
for i, col in enumerate(gram):
    for j, other in enumerate(gram):
        assert dot(col, other) == 49*18*gram[i][j]
assert sum(gram[i][i] for i in range(len(gram))) == 49*18*20
print("matching count / pair projector rank / Gram eigenvalue", len(rows), 20, 18)
histogram = Counter(len(set(m).intersection(standard)) for m in all_m)
assert sum(Fraction(7*j - 4, 126)*n for j, n in histogram.items()) == 0
for j in sorted(histogram):
    print("common edges / multiplicity / coefficient", j, histogram[j],
          Fraction(7*j-4, 126))

# Arguments left in the length-nineteen difference after an open
# bracket with a degree-six initial anomaly, through five vectors.
for k in [7, 8]:
    for q, colours in [(4, 2), (6, 2), (6, 3)]:
        count = []
        for x in range(6 - (6-q)):
            amin, amax = k-colours+1, min(k, (19-x)//2)
            count.append((x, amin, amax))
        print("target / anomaly letters / colours / (x,min,max)", k, q, colours, count)
