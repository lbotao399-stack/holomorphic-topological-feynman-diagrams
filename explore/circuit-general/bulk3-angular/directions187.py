"""Field-uniform classification of all original labels on graph 187."""

from collections import Counter
from itertools import combinations
from hashlib import sha256
from one_square import g, m, Matrix
from directions181 import rows, separate
import json


def normal():
    d = g.load(187)
    T = Matrix([[2, 0, -1], [0, 2, -1], [0, 0, 1]])
    E = [(T * Matrix([g.vector(v) for v in e])).tolist() for e in d["currents"]]
    B = Matrix([g.vector(d["bare"]), E[0][0]] + [E[j][2] for j in (0, 1, 7)])
    T = B.inv()
    U = []
    c, *u = (Matrix(E[0]) * T).tolist()[1][1:]
    for e in E:
        a, b, t = (Matrix(e) * T).tolist()
        assert not any(a[2:]) and not t[1]
        assert b[1:] == [a[1] * x for x in (c, *u)]
        U.append((a[1], *t[2:], a[0], b[0], t[0]))
    assert Matrix(U).rank() == 7
    return U, c, u


def kind(U, c, u):
    if len(U) < 4 or Matrix([r[:4] for r in U]).rank() < 4:
        return "none", None
    if Matrix([[r[0], r[4], r[5]] for r in U]).rank() < 3:
        return "bare", None
    H = [r[4:] for r in U[4:]]
    if any(r == (0, 0, 1) for r in H):
        return "all", None
    if Matrix(H + [(1, c, 0)]).rank() != len(H):
        return "bare", None

    # The only remaining cases are isolated on the second exceptional line.
    assert len(H) == 2
    b = -H[1][2]
    assert all(-r[0] * b * c + r[1] * b + r[2] == 0 for r in H)
    v = [(x[5] - c * x[4]) * b + x[6] for x in U[:4]]
    value = v[0] - b * sum(a * z for a, z in zip(u, v[1:]))
    return ("all" if value else "bare"), dict(b=str(b), determinant=str(value))


def run():
    U, c, u = normal()
    lookup = {}
    counts = Counter()
    isolated = []
    examples = {}
    edges = m.base.DATA[187]["edges"]
    code = sha256()
    for n in range(4, 17):
        for T in combinations(range(16), n):
            v = rows([U[j] for j in T])
            if v not in lookup:
                k, w = kind(v, c, u)
                if w:
                    isolated.append(dict(labels=T, **w))
                lookup[v] = k
            k = lookup[v]
            flags = (k != "none", k == "all", k != "none" and separate(edges, T))
            for l, t in zip(("bare", "full", "padded"), flags):
                if t:
                    examples.setdefault(l, T)
                    counts[l, n] += 1
            code.update((str(T) + str(flags) + "\n").encode())
    assert len(isolated) == 4 and all(r["b"] == "0" for r in isolated)
    return dict(
        slope=str(c),
        odd=list(map(str, u)),
        spaces=Counter(lookup.values()),
        isolated=isolated,
        first=examples,
        counts=[
            [n] + [counts[l, n] for l in ("bare", "full", "padded")]
            for n in range(4, 17)
        ],
        digest=code.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=1))
