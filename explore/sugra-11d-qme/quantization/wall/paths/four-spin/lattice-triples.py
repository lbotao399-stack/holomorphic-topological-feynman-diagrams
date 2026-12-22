"""Exact double-restriction test at the sole exceptional spatial type."""

from fractions import Fraction
from functools import cache
from itertools import combinations, combinations_with_replacement


def add(t, k, v):
    s = t.get(k, 0) + v
    if s:
        t[k] = s
    else:
        t.pop(k, None)


def ax(t, r, h):
    for k, c in r.items():
        add(t, k, h * c)


V = range(5)
H = range(4)
Q = [
    (a, b, c)
    for a in V
    for b, c in combinations_with_replacement(V, 2)
    if not (a == b == c)
]
Q.sort(key=lambda q: -(q[1:].count(4) - (q[0] == 4)))


@cache
def ch(q):
    return q[1:].count(4) - (q[0] == 4)


@cache
def ex(q):
    """Doubled divergence-free quadratic with the indicated leading monomial."""
    a, b, c = q
    t = {q: 2}
    if a == b:
        t[c, c, c] = -1
    if a == c:
        t[b, b, b] = -1
    return t


def repl(t, i, f):
    return t[:i] + (f,) + t[i + 1 :]


@cache
def bracket(x, y):
    d = {}
    for (a, b, c), s in ex(x).items():
        for (u, v, w), r in ex(y).items():
            for i, j in ((v, w), (w, v)):
                if i == a:
                    add(d, (u, *sorted((b, c, j))), s * r)
            for i, j in ((b, c), (c, b)):
                if i == u:
                    add(d, (a, *sorted((v, w, j))), -s * r)
    return d


@cache
def onq(i, j, q):
    """Twice the linear action in Q. Drop the eliminated pure diagonals."""
    d = {}
    for (a, b, c), s in ex(q).items():
        if a == j and not (i == b == c):
            add(d, (i, b, c), s)
        for f, g in ((b, c), (c, b)):
            if f == i and not (a == j == g):
                add(d, (a, min(j, g), max(j, g)), -s)
    return d


def R(i, j, t):
    """Twice the matrix unit on all frame inputs, including exponent seven."""
    e, f, y, z = t
    d = {}
    if i == j:
        d[t] = 14
    if j == f:
        add(d, (e, i, y, z), 2)
    for h, s in enumerate(e):
        if s == i:
            add(d, (repl(e, h, j), f, y, z), -2)
    for y1, c in onq(i, j, y).items():
        add(d, (e, f, y1, z), c)
    for z1, c in onq(i, j, z).items():
        add(d, (e, f, y, z1), c)
    return d


def D(x, y, z, e, f):
    """Hessian and polarization terms for x acting on the evaluation at y,z.

    The common factor four clears the doubled matrix-unit convention.
    Delay the gradient relations and antisymmetry until final evaluation.
    """
    t = e, f, y, z
    d = {}
    for (a, b, c), s in ex(x).items():
        if a < 4:
            for h, v in R(a, c, t).items():
                ax(d, R(a, b, h), s * v)
            if a == b:
                ax(d, R(a, c, t), -2 * s)
        for h, j in enumerate(e):
            if j == a:
                ax(d, R(h, c, (repl(e, h, b), f, y, z)), 2 * s)
                ax(d, R(h, b, (repl(e, h, c), f, y, z)), 2 * s)
    o = {}
    for (e, f, u, v), w in d.items():
        if (
            u == v
            or e.count(4) + ch(u) + ch(v) - (f == 4) != 7
            or any(s == i for i, s in enumerate(e))
        ):
            continue
        if u > v:
            u, v, w = v, u, -w
        add(o, (e, f, u, v), w)
    return o


def cyc(x, y, z, e, f):
    d = {}
    ax(d, D(x, y, z, e, f), 1)
    ax(d, D(y, z, x, e, f), 1)
    ax(d, D(z, x, y, e, f), 1)
    return d


def pot():
    """At most one horizontal potential input, modulo each row gradient."""
    e = (4,) * 4
    yield e
    for i in H:
        for j in H:
            if i != j:
                yield repl(e, i, j)


class Rank:
    def __init__(self):
        self.piv = {}

    def add(self, d):
        while d:
            j = min(d)
            if j not in self.piv:
                self.piv[j] = {k: Fraction(v, d[j]) for k, v in d.items()}
                return True
            ax(d, self.piv[j], -d[j])
        return False

    def __len__(self):
        return len(self.piv)


def relations(c):
    """Exact dependencies of the alternating bracket at fixed fifth charge."""
    piv = {}
    for t in combinations(Q, 3):
        if sum(map(ch, t)) != c:
            continue
        x, y, z = t
        d = {}
        for u, v, w in ((x, y, z), (y, z, x), (z, x, y)):
            for b, k in bracket(u, v).items():
                add(d, (b, w), k)
        if not d:
            continue
        r = {t: 1}
        while d:
            j = min(d)
            if j not in piv:
                h = Fraction(1, d[j])
                piv[j] = (
                    {k: v * h for k, v in d.items()},
                    {k: v * h for k, v in r.items()},
                )
                break
            a, b = piv[j]
            ax(r, b, -d[j])
            ax(d, a, -d[j])
        else:
            yield r


def main():
    assert __debug__ and len(Q) == 70
    cols = set()
    for u, v in combinations(Q, 2):
        for e in pot():
            for f in V:
                if e.count(4) + ch(u) + ch(v) - (f == 4) == 7:
                    cols.add((e, f, min(u, v), max(u, v)))
    rank = Rank()
    images = {}
    for w in sorted(cols):
        e, f, u, v = w
        img = bracket(u, v)
        images[w] = (
            {(e, f, h): z for h, z in img.items()} if e.count(4) == 4 and f < 4 else {}
        )
    br = Rank()
    for r in images.values():
        br.add(r.copy())
    assert len(cols) == 550 and len(br) == 16
    print("array coordinates", len(cols), "bracket rank", len(br))

    def test(d):
        assert d.keys() <= cols
        t = {}
        for k, v in d.items():
            ax(t, images[k], v)
        assert not t
        rank.add(d)

    n = 0
    for x, y, z in combinations(Q, 3):
        c = ch(x) + ch(y) + ch(z)
        if c < 3 or any(bracket(u, v) for u, v in ((x, y), (x, z), (y, z))):
            continue
        for e in pot():
            for f in V:
                if e.count(4) + c - (f == 4) != 7:
                    continue
                n += 1
                test(cyc(x, y, z, e, f))
    print("commuting tests", n, "rank", len(rank))
    for i, rel in enumerate(relations(3), 1):
        for f in H:
            d = {}
            for t, v in rel.items():
                ax(d, cyc(*t, (4,) * 4, f), v)
            test(d)
        if len(rank) + len(br) == len(cols):
            break
    assert len(rank) + len(br) == len(cols)
    print("additional kernel triples", i, "total rank", len(rank))


if __name__ == "__main__":
    main()
