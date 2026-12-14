"""Sharp supports in the even/odd normal form on graph 171."""

from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
from flint import fmpq as Q, fmpq_mat as M, fmpq_poly as P
from directions181 import rows, separate


def formal():
    # First three columns multiply the bare row in the three source characters.
    # The remaining columns lift one even and four odd responses.
    return [
        (0, 1, 1, 0, 1, -1, -1, -1),
        (1, 0, -1, -1, 0, 1, 1, 1),
        (-1, -1, 0, 1, -1, 0, 0, 0),
        (1, 0, 1, -1, 0, -1, -1, -1),
        (-1, 1, 0, 1, 1, 0, 0, 0),
        (0, 0, 0, 2, 0, 0, 0, 0),
        (0, 0, 0, -1, 1, 0, 0, 0),
        (0, 0, 0, -1, -1, 0, 0, 0),
        (0, 0, 0, 0, 0, 1, 0, 0),
        (1, 0, -1, -1, 0, 0, 1, 1),
        (1, 0, 1, -1, 0, 0, -1, -1),
        (0, 0, 0, 1, 0, 0, -1, 0),
        (0, 0, 0, 1, 0, 0, 1, 0),
        (1, 0, -1, 0, 0, 0, 0, 1),
        (1, 0, 1, 0, 0, 0, 0, -1),
        (0, 0, 0, 0, 0, 0, 0, 1),
    ]


def tensor():
    d = json.loads(Path(__file__).with_name("current_171.json").read_bytes())
    keys = ["1", "z3", "z5", "z3*z3"]

    def vector(row):
        assert set(row) <= set(keys)
        return [Q(row.get(k, "0")) for k in keys]

    K = vector(d["bare"])
    T = M([[1, 1, -1], [1, -1, 0], [0, 0, 1]])
    E = [(T * M([vector(c) for c in e])).tolist() for e in d["currents"]]
    J = (6, 8, 12, 15)
    A = E[11][0]
    X = [E[j][1] for j in J]
    Y = [E[j][2] for j in J]
    V = M([K, A, *X, *Y])
    W = M(formal())
    assert W.rank() == 8
    for v, e in zip(formal(), E):
        a, b, c, s, *u = v
        coeff = M([[a, s] + [0] * 8, [b, 0] + u + [0] * 4, [c, 0] + [0] * 4 + u])
        assert (coeff * V).tolist() == e
    assert Y[-1] == [v * 3 / 8 for v in K]
    # Use the third non-bare coordinate for the even response.
    base = next(
        M([K, a, b, A]) for a, b in combinations(X + Y, 2) if M([K, a, b, A]).det()
    )
    inv = base.inv()
    return [(M(w) * inv).tolist() for w in (X, Y)]


def normal(X, Y):
    C = M([[X[i][1], Y[i][1], X[i][2], Y[i][2]] for i in range(4)])
    assert C.rank() == 4
    R = (C.inv() * M([[X[i][3], Y[i][3]] for i in range(4)])).tolist()
    F = [P([R[j + 1][0], R[j + 1][1] - R[j][0], -R[j][1]]) for j in (0, 2)]
    f, g = F
    t = P([0, 1])
    D = M([[a[i] for i in range(4)] for a in (-g, -t * g, f, t * f)])
    assert D.det()
    L = (M([[1, 0, 0, 2]]) * D.inv()).tolist()[0]
    l, r = P(L[:2]), P(L[2:])
    assert f * r - g * l == 1 + 2 * t**3
    # The dual is the functional vanishing on both quadratics.
    dual = [
        (-1) ** i * M([[a[k] for k in range(3) if k != i] for a in F]).det()
        for i in range(3)
    ]
    d = dual[0] * dual[2] - dual[1] ** 2
    assert d < 0
    a, b, c = dual
    # tr(D^2)I - tr(D)D, as an ordinary binary quadratic.
    positive = [2 * b * b + c * c - a * c, -2 * b * (a + c), 2 * b * b + a * a - a * c]
    assert positive[0] > 0 and positive[1] ** 2 < 4 * positive[0] * positive[2]
    for i, j in combinations(range(3), 2):
        U = M([[f[i], f[j]], [g[i], g[j]]])
        if U.det():
            u, v = (M([[positive[i], positive[j]]]) * U.inv()).tolist()[0]
            break
    assert u * f + v * g == P(positive)
    return (C.inv(), F), dict(
        definite_pair=[str(u), str(v)],
        q=[[str(a[i]) for i in range(3)] for a in F],
        linear=list(map(str, L)),
        dual=list(map(str, dual)),
        signature="indefinite",
    )


def det(A):
    a, b, c = A
    return sum(
        a[j] * (b[(j + 1) % 3] * c[(j + 2) % 3] - b[(j + 2) % 3] * c[(j + 1) % 3])
        for j in range(3)
    )


def poly(A, B):
    return [[P([a, b]) for a, b in zip(u, v)] for u, v in zip(A.tolist(), B.tolist())]


def cubic(c):
    if c.degree() < 3 or any(f.degree() == 1 for f, e in c.factor()[1]):
        return None
    return tuple(map(str, c / c[3]))


def condition(H, X, Y, Z):
    # Return 0 for failure already over Q, 1 for Q only, 2 for Q and R, 3 for all.
    if not any(r[0] for r in H):
        return 0, None
    W = M([r[1:] for r in H])
    k = W.rank()
    if k < 3:
        return 0, None
    if k == 3:
        if len(H) == 3:
            B = poly(W * X, W * Y)
            for i in range(3):
                B[i][2] = P([H[i][0]])
            if det(B):
                return 0, None
        T = M(rows(W.tolist()))
        c = cubic(det(poly(T * X, T * Y)))
        return int(bool(c)), c
    if len(H) == 5:
        return 3, None
    inv, (f, g) = Z
    v = (inv * W.inv() * M([[r[0]] for r in H])).tolist()
    u, w = [P([v[i + 1][0], -v[i][0]]) for i in (0, 2)]
    h = f * w - g * u
    assert h
    if u[0] * w[1] != u[1] * w[0]:
        c = cubic(h)
        return int(bool(c)), c
    # L=l times a nonzero constant pair. At l=0 no choice of s gives a defect.
    q = u or w
    a = h // q
    assert q * a == h
    if a.degree() < 2:
        if q.degree():
            return 0, None
        return (0 if a.degree() == 1 else 3), None
    D = a[1] ** 2 - 4 * a[2] * a[0]
    if D < 0:
        return 2, None
    if D == 0 and q.degree() and not a(-q[0] / q[1]):
        return 3, None
    return int(all(f.degree() > 1 for f, e in a.factor()[1])), None


def fields(classes, stats):
    from math import isqrt, lcm
    from flint import fmpz_poly

    records = []
    products = [1]
    for c in classes:
        r = list(map(Q, c))
        m = lcm(*(int(v.q) for v in r))
        f = fmpz_poly([int(m * v) for v in r])
        D = int(f.discriminant())
        plus = [d * D for d in products]
        assert all(x < 0 or isqrt(x) ** 2 != x for x in plus)
        products.extend(plus)
        records.append(
            dict(
                coefficients=[str(v) for v in f],
                real=3 if D > 0 else 1,
                counts=[stats[c, n] for n in range(3, 17)],
            )
        )
    return records


def run():
    from z5_first import ROWS

    X, Y = tensor()
    Z, result = normal(X, Y)
    U = formal()
    X, Y = [M([a[1:] for a in B]) for B in (X, Y)]
    seen = {}
    first = {}
    totals = Counter()
    stats = Counter()
    h = sha256()
    for n in range(3, 17):
        for T in combinations(range(16), n):
            W = rows([U[j][3:] for j in T])
            if W not in seen:
                seen[W] = condition(W, X, Y, Z)
            k, c = seen[W]
            if k in (1, 2):
                assert c
            if c:
                stats[c, n] += 1
            b = separate(ROWS[171]["edges"], T)
            h.update(bytes(T) + bytes([19, k, b]))
            for i in range(1, k + 1):
                for flag in range(1 + int(b)):
                    o = ("padded_" if flag else "bare_") + ["Q", "R", "C"][i - 1]
                    totals[n, o] += 1
                    first.setdefault(o, T)
    classes = sorted({j for k, j in seen.values() if j})
    return dict(
        result,
        classes=fields(classes, stats),
        order=sorted(first),
        profiles=Counter(k for k, v in seen.values()),
        cubics=len(classes),
        first=first,
        counts=[[n] + [totals[n, key] for key in sorted(first)] for n in range(3, 17)],
        sha256=h.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
