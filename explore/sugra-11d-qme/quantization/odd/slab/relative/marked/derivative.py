"""A chain identity at the repeated pair, with the bracket of polynomial fields."""

from collections import Counter
from itertools import combinations


# Symbols u, v, w stand for x_2, x_3, x_1 x_4.
# Only u, v and the fifth coordinate z have nonzero vector components.
def mono(coefficient, component):
    return ((component, "".join(sorted(coefficient)), 1),)


def vertical(coefficient):
    return mono(coefficient, "z")


def bracket(x, y):
    terms = Counter()
    for i, f, a in x:
        for j, g, b in y:
            if i in g:
                terms[j, "".join(sorted(f + g.replace(i, "", 1)))] += a * b * g.count(i)
            if j in f:
                terms[i, "".join(sorted(g + f.replace(j, "", 1)))] -= a * b * f.count(j)
    return tuple((i, f, c) for (i, f), c in sorted(terms.items()) if c)


def eigen(x):
    values = {f.count("u") - f.count("v") - (i == "u") + (i == "v") for i, f, _ in x}
    assert len(values) == 1
    return values.pop()


def reduce_word(x, y=()):
    """Multilinearity, alternation and the already removed profile 224."""
    if x:
        for i, g in enumerate(x):
            if len(g) != 1 or g[0][2] != 1:
                for j, f, c in g:
                    m = replace_field(x, i, mono(f, j))
                    for w, d in reduce_word(m, y):
                        yield w, c * d
                return
    if y:
        for j, f, c in y:
            for w, d in reduce_word(x):
                yield (w, mono(f, j)), c * d
        return
    if len(set(x)) != len(x):
        return
    orders = sorted(len(g[0][1]) + g[0][1].count("w") for g in x)
    if orders[-1] > 3:
        assert orders == [2, 2, 4]
        return
    sg = (-1) ** sum(x[i] > x[j] for i, j in combinations(range(len(x)), 2))
    yield tuple(sorted(x)), sg


def replace_field(x, i, g):
    return x[:i] + (g,) + x[i + 1 :]


def four(x):
    for i, j in combinations(range(4), 2):
        for w, c in reduce_word(
            (bracket(x[i], x[j]),) + x[:i] + x[i + 1 : j] + x[j + 1 :]
        ):
            yield w, (-1) ** (i + j) * c
    for i, g in enumerate(x):
        for w, c in reduce_word(x[:i] + x[i + 1 :], g):
            yield w, (-1) ** i * eigen(g) * c


def five(x, y):
    for i, j in combinations(range(4), 2):
        for w, c in reduce_word(
            (bracket(x[i], x[j]),) + x[:i] + x[i + 1 : j] + x[j + 1 :], y
        ):
            yield w, (-1) ** (i + j) * c
    for i, g in enumerate(x):
        if bracket(g, y):
            for w, c in reduce_word(x[:i] + x[i + 1 :], bracket(g, y)):
                yield w, (-1) ** (i + 1) * c


def action(e, x, y):
    for i, g in enumerate(x):
        yield from reduce_word(replace_field(x, i, bracket(e, g)), y)
    if bracket(e, y):
        yield from reduce_word(x, bracket(e, y))


E = mono("u", "v")
F = mono("vv", "u")
H = bracket(E, F)
P = mono("w", "v")
uv, w, wu, uvv, uu, vvv = map(vertical, ("uv", "w", "wu", "uvv", "uu", "vvv"))
rows = [
    (-1, four((H, uv, w, wu))),
    (-5, four((uv, uvv, P, w))),
    (-1, five((F, uv, uu, w), P)),
    (-1, five((uv, uu, P, w), F)),
    (-1, action(E, (F, uv, w), wu)),
    (+1, action(E, (uv, P, w), vvv)),
    (-1, action(E, (vvv, uv, w), P)),
    (-1, action(E, (uv, w, wu), F)),
]
ans = Counter()
for a, r in rows:
    for t, s in r:
        ans[t] += a * s
target = Counter({t: 6 * s for t, s in reduce_word((uvv, w, wu))})
assert ans == target and len(target) == 1
print("eight equations give six times the derivative on uv^2, w, wu")
