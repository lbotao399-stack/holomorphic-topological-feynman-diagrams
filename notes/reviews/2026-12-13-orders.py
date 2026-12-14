"""Replay seven scalar reductions with cycle minors and base-eight weights."""

from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from itertools import combinations
import sys, runpy, json
from flint import fmpz_mat as M, fmpz_mpoly_ctx

R = Path(__file__).resolve().parent
G = R.parents[1] / "explore/circuit-general"
sys.path.insert(0, str(G / "bulk3-angular"))
import residual

cycles = runpy.run_path(str(R / "2026-12-13-universal-frame.py"))["cycles"]


def polynomial(edges):
    C = cycles(edges)[1]
    n = C.nrows()
    m = len(edges)
    ctx = fmpz_mpoly_ctx.get(tuple("x" + str(j) for j in range(m)))
    rows = C.transpose().tolist()
    support = {}
    for I in combinations(range(m), n):
        d = M([rows[k] for k in I]).det()
        if d:
            assert abs(d) == 1
            support[tuple(int(j in I) for j in range(m))] = int(d * d)
    return ctx.from_dict(support)


def check(test, row):
    order = test["order"]
    E = (row["dual"] if test["dual"] else row)["edges"]
    m = len(E)
    assert sorted(order) == list(range(m))
    U = polynomial(E)
    n = int(U.total_degree())
    if test["dual"]:
        assert polynomial(row["edges"]).to_dict() == {
            tuple(1 - v for v in u): c for u, c in U.terms()
        }
    assert len(U) == test["trees"] and n == test["loops"]
    X = residual.X = U.context().gens()
    (v,) = set.intersection(*(set(E[i]) for i in order[:3]))
    arms = residual.arms(U, E, v)
    assert arms["tree_terms"] == test["star"]["terms"][0]
    assert sorted(arms["arm_terms"]) == sorted(test["star"]["terms"][1:4])
    P = [U]
    L = set()
    steps = []
    weights = [8 ** (m - 1 - order.index(i)) for i in range(m)]

    def val(f):
        return min(
            (sum(int(u) * w for u, w in zip(p, weights)), int(c)) for p, c in f.terms()
        )

    for j, t in zip(order[:-1], test["steps"], strict=True):
        assert len(P) == t["divisors"] and len(L) == t["compatible"] and j == t["edge"]
        scale = defaultdict(Counter)
        for f in P:
            assert max(f.degrees()) <= 3
            if f.degrees()[j]:
                a, b = val(f - f.derivative(j) * X[j])
                c, d = val(f.derivative(j))
                assert abs(b) == abs(d)
                scale[a - c][-b // d] += 1
        assert all(len(z) == 1 for z in scale.values())
        record = sorted(
            (z, s, count) for z, h in scale.items() for s, count in h.items()
        )
        assert all(max(map(abs, u)) <= 2 for u, _, _ in t["scales"])
        assert record == sorted(
            (sum(x * 8**j for j, x in enumerate(reversed(u))), s, count)
            for u, s, count in t["scales"]
        )
        steps.append((len(P), len(L), record))
        P, L = residual.reduce_graph(P, L, j)
    assert not P and not L
    d = min(2 * n - 3, 2 * (m - n) - 3)
    weight = m - 3 - int(d <= m - 4)
    assert weight == test["weight"]
    return dict(
        case=test["case"],
        trees=len(U),
        arms=arms,
        divisors=sum(x[0] for x in steps),
        compatible=sum(x[1] for x in steps),
        weight=weight,
        sha256=sha256(json.dumps(steps, separators=(",", ":")).encode()).hexdigest(),
    )


if __name__ == "__main__":
    rows = json.loads((R / "2026-12-13-source-support-weight.json").read_bytes())[
        "cores"
    ]
    tests = json.loads((G / "source-support/orders.json").read_bytes())
    print(
        json.dumps([check(t, rows[t["case"]]) for t in tests], indent=1, sort_keys=True)
    )
