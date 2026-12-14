"""Check signed ordered reductions by cycle minors and weighted valuations."""

from collections import Counter, defaultdict
from hashlib import sha256
import json

prev = __import__("2026-12-13-orders")
polynomial, residual, R, G = prev.polynomial, prev.residual, prev.R, prev.G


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
                assert abs(b) in (abs(d), 2 * abs(d))
                scale[a - c][-b // d] += 1
        assert all(
            any(set(z) <= h for h in ({-1, 1}, {-2, -1}, {1, 2}))
            for z in scale.values()
        )
        record = sorted(
            (z, s, count) for z, h in scale.items() for s, count in h.items()
        )
        assert all(max(map(abs, u)) <= 1 for u, _, _ in t["scales"])
        assert record == sorted(
            (sum(x * 8**j for j, x in enumerate(reversed(u))), s, count)
            for u, s, count in t["scales"]
        )
        steps.append((len(P), len(L), record))
        P, L = residual.reduce_graph(P, L, j)
    assert not P and not L
    mixed = []
    for k, (_, _, a) in enumerate(steps):
        Q = defaultdict(list)
        for z, s, c in a:
            Q[z].append(s)
        mixed += [(k, z, v) for z, v in sorted(Q.items()) if len(v) > 1]
    assert [(k, z) for k, z, v in mixed] == [
        (k, sum(x * 8**j for j, x in enumerate(reversed(w)))) for k, w in test["mixed"]
    ]
    d = min(2 * n - 3, 2 * (m - n) - 3)
    weight = m - 3 - int(d <= m - 4)
    assert weight == test["weight"]
    return dict(
        case=test["case"],
        trees=len(U),
        arms=arms,
        mixed=mixed,
        divisors=sum(x[0] for x in steps),
        compatible=sum(x[1] for x in steps),
        weight=weight,
        sha256=sha256(json.dumps(steps, separators=(",", ":")).encode()).hexdigest(),
    )


if __name__ == "__main__":
    rows = json.loads((R / "2026-12-13-source-support-weight.json").read_bytes())[
        "cores"
    ]
    tests = json.loads((G / "source-support/signed_orders.json").read_bytes())
    print(
        json.dumps([check(t, rows[t["case"]]) for t in tests], indent=1, sort_keys=True)
    )
