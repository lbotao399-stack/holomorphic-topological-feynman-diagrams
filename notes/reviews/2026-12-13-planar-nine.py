"""Direct labelled primitive replay on the planar inputs."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import combinations, permutations
from pathlib import Path
from math import prod
import json
from flint import fmpz_mat
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
D = json.loads((DATA / "ward.json").read_text())
E = tuple(tuple(int(i == j) for j in range(5)) for i in range(5))


def urn():
    random = np.random.RandomState(6365)
    while True:
        yield from map(int, random.randint(2**32, size=8192, dtype=np.uint32))


def initial(x, k, take):
    while True:
        lists = [[] for _ in range(k)]
        for i in range(x, 7):
            row = lists[take(k)]
            if len(row) == 2:
                break
            row.append(i)
        else:
            n = 5 * k - 2 * (7 - x) + x
            perms = sum(([i] * (2 if i < x else 1) for i in range(7)), [])
            while len(perms) < n:
                perms.append(take(7))
            while n:
                j = take(n)
                n -= 1
                perms[j], perms[n] = perms[n], perms[j]
            if any(i == perms[i] for i in range(x)):
                continue
            out = []
            n = x
            for R in lists:
                p = R.copy()
                while len(R) + len(p) < 5:
                    if perms[n] in p:
                        break
                    p.append(perms[n])
                    n += 1
                if len(R) + len(p) != 5:
                    break
                out.append(tuple(sorted(p) + [j + 8 for j in R]))
            else:
                yield [(1, tuple(out), tuple(perms[:x]))]


def expanded(x, k, take):
    m = 1 + take(1)
    order = list(range(7))
    for i in range(x, x + m):
        j = i + take(7 - i)
        order[i], order[j] = order[j], order[i]
    while True:
        lists = [[] for _ in range(k)]
        for i in order[x + m :]:
            a = lists[take(k)]
            if len(a) == 4:
                break
            a.extend([i, i + 8])
        else:
            bag = sum(([i] * (2 if i < x else 1) for i in range(7)), [])
            while len(bag) < 5 * k + x - 2 * (7 - x):
                bag.append(take(7))
            bag.extend([16, 24])
            row = []
            for R in lists + [[]]:
                if len(row) == 5 * k:
                    width = x
                else:
                    width = 5
                row.extend(R)
                for _ in range(width - len(R)):
                    j = take(len(bag))
                    row.append(bag[j])
                    bag[j] = bag[-1]
                    bag.pop()
            a, b = row.index(16), row.index(24)
            if a // 5 == b // 5 and a < 5 * k:
                continue
            break
    out = []
    for s in [1, -1]:
        row[a], row[b] = order[x], order[x] + 8
        v = tuple(tuple(row[j : j + 5]) for j in range(0, 5 * k, 5))
        if all(len(set(t)) == 5 for t in v) and all(row[5 * k + i] != i for i in range(x)):
            out.append((s, v, tuple(row[5 * k :])))
        a, b = b, a
    return out


@cache
def basis(x):
    seed = urn()

    def take(n):
        return next(seed) % n

    k = 5 - x // 2
    symbols = initial(x, k, take)
    table = D["positive_current_primitive"][-1 - x // 2]
    selected = D["rank_certificates"][x]["basis"]
    weights = dict(zip(selected, table["numerators"], strict=True))
    out = Counter()
    for j in range(max(selected) + 1):
        if j < (1400 if x else 10000):
            rows = next(symbols)
        else:
            assert j < 3400
            while not (rows := expanded(x, k, take)):
                pass
        if j in weights:
            for s, v, a in rows:
                out[v, a] += s * weights[j]
    return tuple((v, a, w) for (v, a), w in out.items() if w), table["denominator"]


def total(W):
    return tuple(sum(col) for col in zip(*(p for p, a in W)))


def neg(p):
    return tuple(-x for x in p)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


@cache
def det(*v):
    if len(set(v)) != 5:
        return 0
    return int(fmpz_mat(v).det())


def bracket(a, b, u, v):
    return dot(a, u) * dot(b, v) - dot(a, v) * dot(b, u)


def fusions(X, forms, x):
    out = Counter()
    for choice in combinations(range(9), 3 + x // 2):
        f = [forms[i] for i in choice]
        remain = tuple(sorted(forms[i] for i in range(9) if i not in choice))
        if not x:
            r = total([X] + f)
            # Two external form determinants and one evaluation on the vector pair.
            p = tuple(v[0] for v in f) + (X[0],)
            d = tuple(det(*p, a) for q, a in f)
            u = tuple(
                sum(
                    bracket(q, a, e, X[1]) * d[(i + 1) % 3] * d[(i + 2) % 3]
                    for i, (q, a) in enumerate(f)
                )
                for e in E
            )
            if any(u):
                out[tuple(sorted(((r, u),) + remain))] += 1
        else:
            r = total(f)
            p = tuple(v[0] for v in f)
            u = []
            for e in E:
                tail = f + [(neg(r), e)]
                d = tuple(det(*p, a) for q, a in tail)
                value = 0
                for i, j in combinations(range(5), 2):
                    left = [k for k in range(5) if k not in (i, j)]
                    for m in left:
                        a, b = [t for t in left if t != m]
                        value += d[i] * d[j] * det(*tail[a], *tail[b], tail[m][1])
                u.append(value)
            assert not dot(u, r)
            if any(u):
                out[((r, tuple(u)), X) + remain] += 1
    return out


def apply(W, x):
    words, den = basis(x)

    def value(V):
        flat = tuple(p for p, a in V) + (None,) + tuple(a for p, a in V)

        def calc(row):
            return det(*(flat[i] for i in row))

        v = 0
        for rows, subs, w in words:
            for i, j in enumerate(subs):
                w *= dot(flat[i + 8], flat[j])
                if not w:
                    break
            if not w:
                continue
            for row in rows:
                w *= calc(row)
                if not w:
                    break
            v += w
        return v

    v = 0
    for tail, n in Counter(permutations(W[x:])).items():
        r = value(W[:x] + tail)
        if x:
            r -= value((W[1], W[0]) + tail)
        v += n * r
    return Fraction(v, den * (5 if x else 1))


def check(a, b, shape):
    X = E[0], neg(E[1])
    q = (a, b, 0, 0, 0)
    normal = (
        [(E[2], E[4]), (E[3], E[4])] * 3
        if shape == "pair"
        else [(E[i], E[(i - 1) % 3 + 2]) for i in (2, 3, 4)] * 2
    )
    small = [(E[1], E[2]), (q, E[3])]
    forms = small + [(neg(total(normal + small + [X])), E[4])] + normal
    result = []
    for x in [0, 2]:
        book = fusions(X, forms, x)
        result.append(
            (sum(book.values()), len(book), sum(m * apply(w, x) for w, m in book.items()))
        )
    return result, boundary(X, forms)


def orderings(X):
    pairs = tuple(Counter(X).items())
    buf = [None] * len(X)
    counts = [m for _, m in pairs]

    def gen(i):
        if i == len(X):
            yield tuple(buf)
            return
        for j, (p, m) in enumerate(pairs):
            if counts[j]:
                counts[j] -= 1
                buf[i] = p
                yield from gen(i + 1)
                counts[j] += 1

    yield from gen(0)


def mnine(f):
    a, b, c, d, e, g, h, i, j = f
    v = det(*a, *d, b[0]) * det(*b, *e, a[0])
    if not v:
        return (0, 0)

    def k(u, w):
        return det(*u, w[0], b[0], c[0])

    def u(w, z):
        return det(*c, a[0], w[0], z[0])

    return (
        v * u(d, e) * k(g, h) * k(h, g) * k(i, j) * k(j, i),
        v * u(g, h) * k(g, i) * k(h, j) * k(i, d) * k(j, e),
    )


def mseven(Y, X, f):
    a, b, c, d, e, g, h = f
    v = bracket(*a, Y[1], X[1])
    if not v:
        return (0, 0)

    def k(u, w, s, t):
        return det(*u, w[0], s[0], t[0])

    return (
        v
        * k(b, c, Y, X)
        * k(c, b, Y, X)
        * k(d, e, X, a)
        * k(e, d, X, a)
        * k(g, h, a, Y)
        * k(h, g, a, Y),
        v
        * k(b, c, Y, X)
        * k(c, d, Y, X)
        * k(d, b, X, a)
        * k(e, g, X, a)
        * k(g, h, a, Y)
        * k(h, e, a, Y),
    )


def boundary(X, forms):
    from math import factorial

    def multiplicity(L):
        return prod(factorial(x) for x in Counter(L).values())

    nine = [[0, 0] for _ in range(9)]
    seven = {}
    for i, (p, a) in enumerate(forms):
        # General minus Lie derivative of the ith form.
        q = total([X, forms[i]])
        v = tuple(-dot(X[1], p) * z - dot(X[1], a) * w for z, w in zip(a, X[0]))
        if not any(v):
            continue
        L = forms.copy()
        L[i] = (q, v)
        m = multiplicity(L)
        for R in orderings(L):
            for j, z in enumerate(mnine(R)):
                nine[i][j] += m * z
    for i, j in combinations(range(9), 2):
        p, c = forms[i]
        q, d = forms[j]
        Y = total([forms[i], forms[j]]), tuple(det(p, c, q, d, e) for e in E)
        T = seven[i, j] = [0, 0]
        if not any(Y[1]):
            continue
        L = [r for k, r in enumerate(forms) if k not in (i, j)]
        m = multiplicity(L)
        for R in orderings(L):
            for s, (z, w) in enumerate(zip(mseven(Y, X, R), mseven(X, Y, R))):
                T[s] += m * (z - w)
    assert not any(any(z) for z in nine[3:])
    assert not any(any(z) for (i, j), z in seven.items() if j >= 3)
    return tuple(zip(*nine[:3])), tuple(zip(*(seven[i] for i in [(1, 2), (0, 2), (0, 1)])))


def endpoints():
    f = json.loads((DATA / "endpoint.json").read_text())
    p = f["momenta"]
    volume = {abs(det(*(tuple(p[i]) for i in I))) for I in combinations(range(10), 5)}
    assert len(volume) == 252 and 0 not in volume
    from random import Random

    rng = Random(8271)
    u = [tuple(rng.randint(-7, 7) for _ in E) for i in range(10)]
    p = [tuple(v) for v in p]
    # Different seven-position test, summing all simple pair seeds.
    I = [0, 1, 3, 5, 6, 8, 9]
    assignments = 0
    for j in I:
        X = [
            [(i == j) * det(u[i], p[i], p[(j + 2) % 10], E[4], E[0])]
            + [det(u[i], E[4], a, b, p[i]) for a, b in combinations(E[:4], 2)]
            for i in I
        ]
        d = int(fmpz_mat(X).det())
        z = 0
        for seq in permutations([i for i in I if i != j]):
            odd = set(range(10)) - {j}
            y = (-1) ** j * X[I.index(j)][0]
            for k in range(5, -1, -1):
                y *= (-1) ** sum(v < seq[k] for v in odd) * X[I.index(seq[k])][k + 1]
                odd.remove(seq[k])
            z += y
            assignments += 1
        assert d and z == d * (-1) ** sum(I)
    tests = []
    for _ in range(31):
        S = sorted(rng.sample(range(10), 7))
        A = {i: tuple(rng.randrange(-6, 7) for _ in E) for i in S}
        L = [[det(A[i], E[4], a, b, p[i]) for a, b in combinations(E[:4], 2)] for i in S]
        v = {}
        for j in S:
            v[j] = (-1) ** S.index(j) * int(
                fmpz_mat([row for i, row in zip(S, L) if i != j]).det()
            )
        tests.append(
            [
                sum(
                    w * det(A[j], p[a], p[b], E[4], e) * (-1 if j == b else 1)
                    for j, w in v.items()
                    if j in (a, b)
                )
                for a, b in combinations(range(10), 2)
                for e in E[:4]
            ]
        )
    assert fmpz_mat(tests).rank() == 20
    return dict(
        koszul_assignments=assignments,
        pair_seeds=len(tests[0]),
        tests=len(tests),
        rank=20,
        distinct_absolute_minors=252,
    )


def audit():
    results = []
    for row in json.loads((DATA / "planar-nine/sewing.json").read_text()):
        a, b = row["momenta"]
        name = row["transverse"]
        J, (C, S) = check(a, b, name)
        (n, m, x), (k, h, y) = J
        assert [n, k] == row["assignments"]
        assert x == Fraction(row["J3_on_P7"]) and y == Fraction(row["P5_on_J5"])
        assert -x - y == Fraction(row["mixed_bracket"])
        for j, part in enumerate(["", "other_"]):
            assert (
                list(C[j]) == row[part + "nine_parts"]
                and list(S[j]) == row[part + "seven_parts"]
            )
        assert 1120 * (-x - y) == 3 * (2 * sum(C[0]) + sum(S[0]))
        assert (
            12 * sum(C[1]) - 3 * sum(C[0]) - 4 * sum(S[1]) == row["eight_times_other_boundary"]
        )
        results.append(
            dict(
                momentum=[a, b],
                shape=name,
                assignments=[n, k],
                classes=[m, h],
                signed_sewings=list(map(str, (-x, -y))),
                bracket=str(-x - y),
                nine=C,
                seven=S,
            )
        )
    return dict(endpoint=endpoints(), cases=results)


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
