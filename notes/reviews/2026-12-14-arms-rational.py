import sys, json, importlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
m = importlib.import_module("2026-12-14-four-direct")
sys.path.insert(0, str(m.base))
import arms
from flint import fmpq_mat as M, nmod_mat as N
from itertools import combinations

d = json.loads((m.base / "arms_rational.json").read_bytes())


def verify(t):
    a, b = t["graphs"]
    S = t["edges"]
    R = M([arms.read(i)[0] for i in [a, b]])
    p, q = next(
        (p, q)
        for p, q in combinations(range(5), 2)
        if R[0, p] * R[1, q] != R[0, q] * R[1, p]
    )
    vals = []
    for j in range(5):
        if j not in [p, q]:
            v = [0] * 5
            v[j] = 1
            v[p], v[q] = (
                M([[R[i, p], R[i, q]] for i in range(2)]).inv()
                * M([[-R[i, j]] for i in range(2)])
            ).entries()
            vals.append(v)
    K = M(vals)
    assert not any((K * R.transpose()).entries())
    forms = []
    for i in (a, b):
        Ms = [M(arms.read(i)[1][e]) * K.transpose() for e in S]
        if "witness" in t:
            v = M([[i] for i in t["witness"]])
            assert M([(W * v).entries() for W in Ms]).rank() < 3
            continue
        W = [L.entries() for L in Ms]
        basis = M(W).rref()
        assert basis[1] == 3

        def val(u):
            return [
                sum(y * z for y, z in zip(u[j : j + 3], (m.x, m.y, m.z)))
                for j in range(0, 9, 3)
            ]

        forms.append(m.primitive(m.det(*[val(w) for w in basis[0].tolist()[:3]])))
    if not forms:
        return 0
    P = t["prime"]
    A, _ = m.quotient(forms, 4, P)
    B, H = m.quotient(forms, 5, P)
    assert len(A) == len(B) == 9

    def mul(r):
        return N([H[tuple(k + int(r == j) for j, k in enumerate(v))] for v in A], P)

    f = (mul(0) * mul(1).inv()).charpoly()
    assert f.degree() == 9 and len(f.factor()[1]) == 1 and f.factor()[1][0][1] == 1
    return 1


n = sum(verify(t) for t in d["tests"])
assert n == 79
from collections import Counter

results = Counter()
src = {(tuple(r["edges"]), tuple(r["graphs"])) for r in d["tests"]}
obs = set()


def active(S, g):
    p = list(range(12))
    for j, (a, b) in enumerate(arms.DATA[g]["edges"]):
        if j in S:
            continue
        u, v = p[a], p[b]
        if u != v:
            p = [u if t == v else t for t in p]
    return len(set(p[8:])) == 4


for S in combinations(range(16), 6):
    q = tuple(i for i in arms.indices if active(S, i))
    results[len(q)] += 1
    if len(q) == 2:
        obs.add((S, q))
assert obs == src
print(
    json.dumps(
        dict(
            census=dict(sorted(results.items())),
            nonics=n,
            rational=len(obs) - n,
            successes=n + sum(v for j, v in results.items() if j >= 3),
        ),
        indent=2,
    )
)
