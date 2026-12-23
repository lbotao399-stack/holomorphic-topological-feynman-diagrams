"""Weighted adjoint checks at both nonlinear map-rank-three models."""

from functools import lru_cache
from itertools import combinations

P = 1009
Z = 4
Y = 3


def sign(axes):
    return (-1) ** sum(i > j for k, i in enumerate(axes) for j in axes[k + 1 :])


def add(c, k, val):
    if val:
        c[k] = (c.get(k, 0) + val) % P
        if not c[k]:
            del c[k]


def term(c, axes, mon, val):
    if len(set(axes)) < len(axes):
        return
    add(c, (tuple(sorted(axes)), tuple(sorted(mon))), val * sign(axes))


def rank(cols):
    pivots = {}
    count = 0
    for c in cols:
        count += 1
        while c:
            top = min(c)
            ref = pivots.get(top)
            if ref is None:
                u = pow(c[top], -1, P)
                pivots[top] = {k: v * u % P for k, v in c.items()}
                break
            m = c[top]
            for k, v in ref.items():
                add(c, k, -v * m)
    return count, len(pivots)


@lru_cache(None)
def mons(W, n, a=0):
    if n == 0:
        return [()]
    return [(i,) + m for i in range(a, 5) if W[i] <= n for m in mons(W, n - W[i], i)]


def derivative(mon):
    for k, i in enumerate(mon):
        yield i, mon[:k] + mon[k + 1 :]


def field_action(j, m, quad):
    c = {}
    for i, g in derivative(m):
        if i == j:
            term(c, (), g, 1)
    for a, v in quad:
        if j == Z:
            for i, g in derivative(m):
                for k, h in derivative(a):
                    term(c, (i, k), g + h, v)
        for i, g in derivative(a):
            if i == j:
                for k, h in derivative(g + m):
                    term(c, (Z, k), h, v)
    return c


def vectors(W, n, R):
    for j, wt in enumerate(W):
        for m in mons(W, n + wt):
            yield field_action(j, m, R)


def wedge_form(m, j, R):
    c = {}
    for k, h in derivative(m):
        for a, v in R:
            for i, g in derivative(a):
                term(c, (Z, i, k, j), h + g, v)
    return c


def forms(W, n, R):
    for j, wt in enumerate(W):
        for m in mons(W, n - wt):
            yield wedge_form(m, j, R)


def check(r):
    W = (3, 3, 3, 2, 2) if r == 3 else (2, 2, 2, 1, 2)
    q = [((i, i), 1) for i in range(r)]
    if r == 2:
        q.append(((2, Z), 2))
    R = q + [((Z if r == 3 else 2, Y, Y), 2)]
    d = 2 * W[0] + W[Z]
    assert all(sum(W[i] for i in m) + W[Z] == d for m, v in R)
    weights = (1, 1, 1, -1, -2) if r == 3 else (1, 1, 4, -4, -2)
    v = Z if r == 3 else 2
    assert sum(weights) == 0 and weights[v] + 2 * weights[Y] + weights[Z] == -6
    print("transverse rank", r)

    def linear():
        for j in range(5):
            for i in range(5):
                yield field_action(j, (i,), q)

    orbit = rank(linear())[1] - 1
    c = rank(wedge_form((i,), j, q) for i, j in combinations(range(5), 2))[1]
    n = rank(
        wedge_form((i, k), j, q)
        for i in range(5)
        for k in range(i, 5)
        for j in range(5)
    )[1]
    assert (orbit, c, n) == (13 + r, 6, 22)
    support = 10 + 40 - orbit
    pairs = 5 + c + n
    print(
        "orbit, support, pairs, passive, parity",
        orbit,
        support,
        pairs,
        support - pairs,
        (pairs + support) % 2,
    )
    print("weight, vectors, divergence and form rank, wedge rank")
    for wt in range(-max(W), 12):
        dim, a = rank(vectors(W, wt, R))
        b = rank(forms(W, wt + sum(W) - d, R))[1]
        print(wt, dim, a, b)
        assert dim == a + b


if __name__ == "__main__":
    check(3)
    check(2)
