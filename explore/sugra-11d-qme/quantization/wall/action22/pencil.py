from collections import Counter
from functools import cache
from itertools import combinations, permutations, product

from flint import fmpz_mat


@cache
def expansion(w):
    """Associative expansion of a right-nested Lie word."""
    if len(w) == 1:
        return ((w, 1),)
    return tuple(
        v for t, s in expansion(w[1:]) for v in [(w[:1] + t, s), (t + w[:1], -s)]
    )


@cache
def bracket(a, b):
    """Right-nested basis ending at the largest letter of the union."""
    c = max(a + b)
    sign = 1
    if c in a:
        a, b = b, a
        sign = -1
    assert b[-1] == c
    return tuple((t + b, sign * s) for t, s in expansion(a))


def subsets(labels, k):
    if k == 1:
        yield (labels,)
        return
    for r in range(len(labels) - k + 1):
        for u in combinations(labels[1:], r):
            l = labels[:1] + u
            for v in subsets(tuple(i for i in labels if i not in l), k - 1):
                yield (l,) + v


def words(labels, k):
    for g in subsets(labels, k):
        yield from product(
            *(tuple(t + a[-1:] for t in permutations(a[:-1])) for a in g)
        )


def sh(V):
    a, b = V
    return tuple(sorted(a)), tuple(sorted(b))


def multiply(terms, part):
    for (a, b), s in terms:
        for (c, d), v in part:
            yield sh((a + c, b + d)), s * v


def pair(u, v):
    return ((((u,), (v,)), 1), (((v,), (u,)), -1))


def tests(k, key, alt):
    """Multilinear slot bases for 11, 21, and (22 or 31)."""
    if k == 2:
        u, v = key
        yield list(pair(u, v))
    elif k == 3:
        for q in (0, 1):
            u, v, w = key[q:] + key[:q]
            yield list(multiply(pair(v, w), [(((u,), ()), 1)]))
    elif k == 4:
        if alt:
            for q in range(1, 4):
                v, u = key[0], key[q]
                w = tuple(a for i, a in enumerate(key) if i not in (0, q))
                yield list(multiply(pair(v, u), [((w, ()), 1)]))
            return
        for q in (0, 1):
            u, v, w, z = key[q:] + key[:q]
            yield list(multiply(pair(u, v), pair(w, z)))
    else:
        raise ValueError


def mask(A, b, i):
    return A[:i] + (b,) + A[i + 1 :]


def action(i, f):
    out = Counter()
    for (a, b), s in f:
        for g, t in enumerate((a, b)):
            for j, v in enumerate(t):
                for u, r in bracket((i,), v):
                    out[sh(mask((a, b), mask(t, u, j), g))] += s * r
    return out


def columns(t, k, alt=False):
    """Actor, adjoint column, marked insertion column."""
    for i in range(t):
        for w in words(tuple(z for z in range(t) if z != i), k):
            for j, g in enumerate(tests(k, w, alt)):
                out = action(i, g)
                if k == 2:
                    u, v = w
                    h = list(multiply(pair(u, v), [((((i,),), ()), 1)]))
                elif k == 3:
                    u, v, s = w[j:] + w[:j]
                    h = (
                        list(multiply(pair(u, (i,)), pair(v, s)))
                        if not alt
                        else list(multiply(pair(v, s), [(((u, (i,)), ()), 1)]))
                    )
                else:
                    h = []
                yield i, out, h


def rank(cols):
    rows = {a: i for i, a in enumerate(set().union(*(c.keys() for c in cols)))}
    m = fmpz_mat(len(rows), len(cols))
    for j, d in enumerate(cols):
        for a, z in d.items():
            if z:
                m[rows[a], j] = z
    return m.rank()


def check(t, k, c, alt=False):
    a = list(columns(t, k, alt))
    b = list(columns(t, k + 1, alt))
    assert len(c) == t and sum(c) == 0
    h = rank([d for _, d, _ in a])
    r = rank([d for _, d, _ in b])
    allcols = []
    for actor, d, f in a:
        col = Counter({(0, s): v for s, v in d.items()})
        for s, v in f:
            col[1, s] += c[actor] * v
        allcols.append(col)
    for _, d, _ in b:
        allcols.append({(1, s): v for s, v in d.items()})
    l = rank(allcols)
    assert l == len(a) + r
    print(
        t,
        ("11 to 21" if k == 2 else ("21 to 31" if alt else "21 to 22")),
        "direction",
        *c,
        "action",
        h,
        "of",
        len(a),
        "target actions",
        r,
        "joint",
        l,
        "kernel tested",
        len(a) - h,
        flush=True,
    )


def verify():
    for alt in (False, True):
        cols = [d for _, d, _ in columns(7, 4, alt)]
        n = rank(cols)
        assert n == len(cols)
        print("seven letters", ("31" if alt else "22"), "rank", n, flush=True)
    for t, c in [(4, (-1, 1, 0, 0)), (5, (-4, 1, 3, 0, 0)), (6, (-40, 1, 3, 9, 27, 0))]:
        check(t, 2, c)
    for alt in (False, True):
        check(6, 3, (-1, 1, 0, 0, 0, 0), alt)


if __name__ == "__main__":
    verify()
