"""Physical sign in the open diagonal of the first-jet lattice, q<=6."""

from fractions import Fraction
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path
import sys

assert __debug__

lattice = run_path(
    sys.argv[1] if len(sys.argv) == 2 else Path(__file__).with_name("lattice.py")
)
cnum = lattice["cnum"]
kind = lattice["kind"]
mats = lattice["mats"]
rank = lattice["rank"]


def add(p, q):
    return tuple(
        (p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0)
        for i in range(max(len(p), len(q)))
    )


def scale(c, p):
    return tuple(c * x for x in p)


def sub(p, q):
    return add(p, scale(-1, q))


def mul(*ps):
    s = (1,)
    for p in ps:
        t = [0] * (len(s) + len(p) - 1)
        for i, x in enumerate(s):
            for j, y in enumerate(p):
                t[i + j] += x * y
        s = tuple(t)
    return s


x = (1, 0, -1)
y = (1, 0, 1)  # y without i
z = (0, 2, 0)
X = mul(x, x)
Y = scale(-1, mul(y, y))
Z = mul(z, z)
assert not any(add(add(X, Y), Z))
one = mul(x, y, z, add(add(mul(X, X), mul(Y, Y)), mul(Z, Z)))
two = mul(sub(X, Y), sub(Y, Z), sub(Z, X))
t0 = []
t1 = []
for u, v, w in [(X, Y, Z), (Y, Z, X), (Z, X, Y)]:
    t0.append(mul(sub(v, w), u, u))
    t1.append(mul(sub(v, w), v, w))
assert rank([{j: y for j, y in enumerate(p) if y} for p in (t0[0], t1[0])]) == 2


def sign_columns(ids):
    out = {}
    for u, index in ids.items():
        if cnum(u):
            continue
        if len(u) == 1:
            assert kind(u[0]) in (1, 5)
            entries = [("one", one)]
        elif len(u) == 2 and all(kind(v) in (1, 5) for v in u):
            entries = [("two", two)]
        elif len(u) == 2 and kind(u[0]) == kind(u[1]) and 2 <= kind(u[0]) <= 4:
            i = kind(u[0]) - 2
            entries = [("triple0", t0[i]), ("triple1", t1[i])]
        else:
            continue
        d = 16 - 2 * len(u)
        for label, p in entries:
            assert len(p) <= d + 1
            v = out.setdefault(label, {})
            for j, t in enumerate(p):
                assert index + j not in v
                if t:
                    v[index + j] = Fraction(t, comb(d, j))
    return out


def dims(mu):
    rows = []
    for c, r, ids, p in mats(mu):
        if not c:
            rows.append(r)
    cols = sign_columns(ids)
    matrix = []
    for col in cols.values():
        v = {}
        for i, row in enumerate(rows):
            x = sum(y * col.get(j, 0) for j, y in row.items())
            if x:
                v[i] = x
        matrix.append(v)
    n = rank(matrix)
    print("shape", mu, "columns", list(cols), "rank", n, "surviving", len(cols) - n)
    return len(cols) - n


nonzero = {}
for q in (0, 2, 4, 6):
    for w in combinations(range(q + 5), 5):
        mu = tuple(reversed([v - j for j, v in enumerate(w)]))
        if sum(mu) == q and mu[0] <= q // 2:
            d = dims(mu)
            if d:
                nonzero[mu] = d
assert nonzero == {(1, 1, 0, 0, 0): 1, (1, 1, 1, 1, 0): 1, (2, 2, 1, 1, 0): 1}
