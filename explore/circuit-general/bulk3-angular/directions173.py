"""All charge strata and all supports on graph 173."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
from collections import Counter
import json
from flint import fmpq_mat as M, fmpq as Q
from directions181 import rows, separate

keys = ["1", "z3", "z5", "z3*z3", "z7"]


def setup():
    d = json.loads(Path(__file__).with_name("current_173.json").read_bytes())

    def vector(row):
        assert set(row) <= set(keys)
        return [Q(row.get(k, "0")) for k in keys]

    X = M([[1, 1, -1], [1, -1, 1], [1, -1, -1]])
    E = [(X * M([vector(c) for c in e])).tolist() for e in d["currents"]]
    A = E[15][0]
    base = M(
        [
            vector(d["bare"]),
            [-t / 2 for t in E[13][1]],
            E[15][1],
            [-t / 2 for t in E[13][2]],
            E[15][2],
        ]
    )
    inv = base.inv()
    p = (M([A]) * inv).tolist()[0]
    assert any(p[1:3]) and any(p[3:5])
    j = next(i for i in (1, 2) if p[i])
    U = []
    for e in E:
        x, y, z = (M(e) * inv).tolist()
        u = x[j] / p[j]
        assert x[1:] == [a * u for a in p[1:]]
        assert not any(y[3:]) and not any(z[1:3])
        U.append((x[0] - u * p[0], y[0], z[0], u, *y[1:3], *z[3:]))
    assert M(U).rank() == 8
    return U, p


def rank(W, I):
    return M([[a[i] for i in I] for a in W]).rank()


# The null vector of the columns carrying the five nonconstant responses.
def relation(W):
    V = rows([a[3:] for a in W])
    assert len(V) == 4
    I = [next(j for j, c in enumerate(r) if c) for r in V]
    k = next(j for j in range(5) if j not in I)
    z = [int(i == k) for i in range(5)]
    for r, i in zip(V, I):
        z[i] = -r[k]
    assert not any(sum(a * b for a, b in zip(z, r)) for r in V)
    return z


S = ((3,), (4, 5), (6, 7))


def classify(W, p):
    n = rank(W, range(3, 8))
    if n < 4:
        return 0
    alone = True
    for I in ((0,), (1,), (2,), (0, 1), (0, 2), (1, 2)):
        J = sum((S[i] for i in I), ())
        if rank(W, J) < len(J):
            return 0
        if alone:
            L = J + I
            alone = any(rank(W, L) > rank(W, [k for k in L if k != i]) for i in I)
    if n == 4:
        z = relation(W)
        terms = [z[0], p[1] * z[1] + p[2] * z[2], p[3] * z[3] + p[4] * z[4]]
        assert terms[0]
        if any(terms[1:]):
            return 0
    if not alone:
        return 1
    assert any(len(W) > rank(W, [k for k in range(8) if k != i]) for i in range(3))
    return 2


def run(edges):
    U, p = setup()
    table = {}
    counts = Counter()
    code = sha256()
    first = {}
    for m in range(4, 17):
        for T in combinations(range(16), m):
            W = rows([U[i] for i in T])
            if W not in table:
                table[W] = classify(W, p)
            score = table[W]
            pad = bool(score and separate(edges, T))
            if pad:
                assert score == 2
            for name, flag in (
                ("supplied", score > 0),
                ("alone", score == 2),
                ("padded", pad),
            ):
                if flag:
                    counts[name, m] += 1
                    first.setdefault(name, T)
            code.update(f"{T}:{score}:{int(pad)}\n".encode())
    return dict(
        relation=list(map(str, p)),
        spaces=Counter(table.values()),
        first=first,
        counts=[
            [i, counts["supplied", i], counts["alone", i], counts["padded", i]]
            for i in range(4, 17)
        ],
        digest=code.hexdigest(),
    )


if __name__ == "__main__":
    from z5_first import ROWS

    edges = ROWS[173]["edges"]
    print(json.dumps(run(edges), indent=1))
