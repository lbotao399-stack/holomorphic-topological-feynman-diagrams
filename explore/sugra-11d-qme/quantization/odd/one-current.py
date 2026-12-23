"""Cusp lifts for two quartics and the neutral-degree test in 11123."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement, product

# Nine quartic rows, ordered by increasing horizontal degree and w,v,u.
ec = [Q(x, 3) for x in (14, 11, 8, 13, 10, 7, 12, 9, 6)]
point = [0] * 6 + [3, -2, -3]
weights = [4, 3, 2] * 3
g = [x * y for x, y in zip(ec, point)]
# T values as monomials in L,P,J,A,B,C,a,b,c.
terms = [
    [(3, 4, 5), (4, 2, 7), (2, 1, 8)],
    [(-2, 0)],
    [(1, 1)],
    [(4, 4, 8), (5, 5, 7)],
    [(-4, 3)],
    [(5, 4)],
    [(6, 7, 8)],
    [(-6, 6)],
    [(9, 7)],
]


def mon(ms):
    out = Q(1)
    for i in ms:
        out *= point[i]
    return out


def normal(w):
    for i, j, k in product(range(5), range(5), range(6)):
        if 4 * i + 3 * j + 2 * k == w:
            yield (6,) * i + (7,) * j + (8,) * k


def pair(i, j):
    return tuple(sorted((i, j)))


def lift(i, j, alpha):
    base = {pair(i, j): mon(alpha)}
    choices = []
    for k, r in [(i, j), (j, i)]:
        for v, *ms in terms[k]:
            vals = alpha + tuple(ms)
            group = []
            for a, b in combinations(range(len(vals)), 2):
                left = tuple(x for pos, x in enumerate(vals) if pos not in (a, b))
                x, y = vals[a], vals[b]
                # E-antiderivative of g_x g_y F_r.
                scale = -Q(v, 6) * mon(left) / (ec[x] * ec[y])
                vec = {}
                for ix, z in [
                    (pair(y, r), g[x]),
                    (pair(x, r), g[y]),
                    (pair(x, y), -g[r]),
                ]:
                    vec[ix] = vec.get(ix, 0) + scale * z
                if vec not in group:
                    group.append(vec)
            choices.append(group)
    for groups in product(*choices):
        out = base.copy()
        for gr in groups:
            for ix, b in gr.items():
                out[ix] = out.get(ix, 0) + b
        yield out


def rank(H, W):
    rows = [
        (i, j)
        for i, j in combinations_with_replacement(range(8), 2)
        if 12 - i // 3 - j // 3 == H
    ]
    piv = {}
    for i, j in rows:
        for alpha in normal(W - weights[i] - weights[j]):
            for col in lift(i, j, alpha):
                x = [Q(col.get(t, 0)) for t in rows]
                for l1, v in enumerate(x):
                    if v:
                        if l1 not in piv:
                            piv[l1] = [c / v for c in x]
                            break
                        x = [a - v * b for a, b in zip(x, piv[l1])]
                if len(piv) == len(rows):
                    return len(piv), len(rows)
    return len(piv), len(rows)


for h, w in product((10, 11, 12), range(10, 15)):
    a, b = rank(h, w)
    print(h, w, b, a)
    assert a == b
for p, degree in product((0, 1), (0, 1)):
    assert 8 + 2 * degree - (3 + 4 * p) <= 7
print("neutral degree below two: minimum regular c power 2")

# The positive-power pair at the cusp. Work in coefficient bidegree (2,2).
pairs = list(combinations_with_replacement(range(3), 2))
labels = [(d, e) for d, e in product(pairs, repeat=2)]
T = [[0, -6, -8], [-2, 0, 0], [0, 1, 0]]


def eliminate(columns):
    piv = {}
    for vec in columns:
        row = [Q(vec.get(key, 0)) for key in labels]
        for ip, w in enumerate(row):
            if not w:
                continue
            if ip not in piv:
                piv[ip] = [v / w for v in row]
                break
            row = [v - w * t for v, t in zip(row, piv[ip])]
    return len(piv)


def addto(col, ij, lm, value):
    entry = (ij, lm)
    col[entry] = col.get(entry, 0) + value


boundaries = []
for i in range(3):
    for ijk in combinations_with_replacement(range(3), 3):
        vec = {}
        for pos, index in enumerate(ijk):
            other = ijk[:pos] + ijk[pos + 1 :]
            for j in range(3):
                v0 = ec[index] * (j == index) - Q(T[index][j], 3)
                addto(vec, pair(i, j), other, v0)
        boundaries.append(vec)
lifts = []
for (a, b), (i, j) in labels:
    vec = {((a, b), (i, j)): Q(1)}
    for f, r in ((i, j), (j, i)):
        for k, t in enumerate(T[f]):
            factor = -Q(t, 6) / (ec[a] * ec[b])
            addto(vec, pair(k, a), pair(b, r), factor * ec[a])
            addto(vec, pair(k, b), pair(a, r), factor * ec[b])
            addto(vec, pair(k, r), pair(a, b), -factor * ec[r])
    lifts.append(vec)
print(
    "positive powers: boundary, joint and target",
    eliminate(boundaries),
    eliminate(boundaries + lifts),
    len(labels),
)
assert eliminate(boundaries + lifts) == 36
