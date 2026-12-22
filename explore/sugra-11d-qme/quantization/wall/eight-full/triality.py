"""Verify the D4 block identity coefficient by coefficient over Q."""
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod

labels = range(8)
left, right = range(4), range(4, 8)
trials = range(1, 4)


def weights(block, index):
    out = []
    for a, b in combinations(block, 2):
        if (a ^ b) == index:
            for x, y in product((-1, 1), repeat=2):
                w = [0]*8
                w[a], w[b] = x, y
                out.append(tuple(w))
    assert len(out) == 8
    return out


def tensor(i, j):
    return [tuple(a+b for a, b in zip(v, w))
            for v in weights(left, i) for w in weights(right, j)]


cross = [w for i in trials for w in tensor(i, i)]
assert len(set(cross)) == len(cross) == 192
for w in cross:
    a, b, c, d = [i for i in labels if w[i]]
    assert a ^ b ^ c ^ d == 0
print("crossing roots", len(cross))


def exponents(total, n):
    if n == 1:
        yield (total,)
        return
    for j in range(total+1):
        for tail in exponents(total-j, n-1):
            yield (j,)+tail


def trace(ws, powers):
    # Cartesian expansion of the diagonal trace.
    factor = factorial(sum(powers)) // prod(map(factorial, powers))
    return factor * sum(prod(w[k]**j for k, j in enumerate(powers) if j)
                        for w in ws)


def delta4(block, index, powers):
    return trace(weights(block, index), powers) - F(sum(
        trace(weights(block, j), powers) for j in trials), 3)


def factored(block, index, powers):
    if sum(powers) == 4:
        return -15*delta4(block, index, powers)
    value = 0
    for k, n in enumerate(powers):
        if n >= 2:
            rest = list(powers)
            rest[k] -= 2
            value += 4*(1 if k in block else 3)*delta4(block, index, rest)
    return F(15, 2)*value


modules = {(i, j): tensor(i, j) for i, j in product(trials, repeat=2)}
for d in (4, 6):
    checked = nonzero = 0
    for powers in exponents(d, 8):
        coefficient = F(1, 2) if d == 6 else F(-5, 8)
        chars = {pair: coefficient*trace(ws, powers) for pair, ws in modules.items()}
        sub = sum(chars[i, i] for i in trials)
        part_l = {i: factored(left, i, powers) for i in trials}
        part_r = {i: factored(right, i, powers) for i in trials}
        for i, j in modules:
            val = 3*chars[i, j]-sub
            assert val == part_l[i]+part_r[j]
            checked += 1
            nonzero += bool(val)
    print("gauge degree / module monomials / nonzero", d, checked, nonzero)

for h in range(6):
    bounds = []
    for a, b, c in [(4, 0, 0), (2, 2, 0), (4, 0, 0), (2, 0, 2)]:
        x = h-c
        allowed = [q for q in range(20) if x >= 0 and q+a >= 8 and 19-x-q+b >= 8]
        bounds.append(max(allowed) if allowed else None)
    print("output vectors / maximum left lengths", h, bounds)
    if h == 5:
        assert bounds == [6, 8, 6, 8]
