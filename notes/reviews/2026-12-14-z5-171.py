"""Independent affine root test for every selected row space on 171."""

from importlib import import_module
from itertools import combinations
from flint import fmpq_mat as M, fmpq_poly as P, fmpz_poly as F
from collections import Counter
from math import isqrt
import sys, json

p = import_module("2026-12-14-z5-path")
p.slots[171] = [22, 23, 25, 26, 36, 37, 38, 46]


def setup():
    d = p.read(171)
    K = p.coeff(d["bare"], 4)
    B = M([K] + [[int(i == j) for i in range(4)] for j in range(1, 4)]).inv()
    W = M([[1, 1, -1], [1, -1, 0], [0, 0, 1]])
    R = []
    for c in d["currents"]:
        t = W * M([p.coeff(x, 4) for x in c]) * B
        R.append([z for y in t.tolist() for z in y[1:]])
    assert M([v[:3] for v in R]).rank() == 1
    rows, n = M(R).transpose().rref()
    assert n == 5
    A = rows.tolist()[:n]
    J = [next(i for i, v in enumerate(x) if v) for x in A]
    return M(A).transpose().tolist(), M([R[i] for i in J])


def decide(T):
    if len(T) < 3 or not any(v for r in T for v in r[:3]):
        return 0, ()
    E, X, Y = [M([r[k : k + 3] for r in T]) for k in (0, 3, 6)]
    # At each ratio, all three-row minors are affine in the even coordinate.
    # Interpolate both columns rather than choose a Kronecker basis.
    V = M([[t**i for i in range(4)] for t in range(4)]).inv()
    F, G = [], []
    for I in combinations(range(len(T)), 3):

        def coeff(h):
            vals = []
            for i in range(4):
                R = (X + i * Y + h * E).tolist()
                vals.append([M([R[j] for j in I]).det()])
            return P((V * M(vals)).entries())

        f = coeff(0)
        g = coeff(1) - f
        assert coeff(2) == f + 2 * g and g.degree() <= 2
        F.append(f)
        G.append(g)
    if M([[f[3], g[2]] for f, g in zip(F, G)]).rank() == int(any(g[2] for g in G)):
        return 0, ()
    d = P([])
    if any(G):
        for i, j in combinations(range(len(F)), 2):
            d = d.gcd(F[i] * G[j] - F[j] * G[i])
    else:
        for f in F:
            d = d.gcd(f)
    if not d:
        return 0, ()
    cubic = set()
    for a, e in d.factor()[1]:
        if not any(g % a for g in G) and any(f % a for f in F):
            continue
        if a.degree() == 1:
            return 0, ()
        assert a.degree() == 3
        cubic.add(tuple(map(str, a / a[3])))
    return (1 if cubic else 3), tuple(sorted(cubic))


def counts():
    A, B = setup()
    stats = Counter()
    classes = {}
    table = []
    for n in range(3, 17):
        v = [0] * 6
        for I in combinations(range(16), n):
            W = p.space([A[i] for i in I])
            if W not in classes:
                classes[W] = decide((M(W) * B).tolist())
            rank, c = classes[W]
            for q in c:
                stats[q, n] += 1
            if not rank:
                continue
            pad = p.padded(171, I)
            for j in range(6):
                v[j] += int((j < 3 or pad) and (rank == 3 or j % 3 == 1))
        table.append([n, *v])
    test = json.loads((p.d / "directions171.json").read_bytes())
    assert table == test["counts"]
    products = [1]
    for z in test["classes"]:
        f = F([int(i) for i in z["coefficients"]])
        d = int(f.discriminant())
        q = tuple(map(str, P(f.coeffs()) / f[3]))
        assert z["counts"] == [stats[q, n] for n in range(3, 17)]
        assert z["real"] == (3 if d > 0 else 1)
        new = [x * d for x in products]
        assert all(v < 0 or isqrt(v) ** 2 != v for v in new)
        products += new
    return dict(
        spaces=Counter(q for q, c in classes.values()),
        table=table,
        products=len(products),
    )


def run(root):
    f = root / "htf171"
    S = p.slots[171]
    if "--reuse" in sys.argv:
        first = p.z.reuse(f, S)
    else:
        bank = p.m.base.calibrate()
        first = p.u.verify_scalar(f, 171, p.slots), [
            p.u.verify_one(f, i, bank) for i in S
        ]
    return dict(integrals=p.tensor(171, first, True), counts=counts())


if __name__ == "__main__":
    print(json.dumps(run(p.z.Archive(sys.argv[1])), indent=1))
