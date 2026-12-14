"""Four exact determinant evaluations and original cut equations for all R1 triples."""

import argparse
from pathlib import Path
from itertools import combinations
from collections import Counter
import json
from fractions import Fraction as F
from hashlib import sha256
from math import gcd, lcm
from flint import fmpz_poly, fmpz_mat


def digest(v):
    return sha256(json.dumps(v).encode()).hexdigest()


def integer(row):
    u = [[F(c) for c in v] for v in row]
    assert all(not any(v[2:]) for v in u)
    m = lcm(*(x.denominator for v in u for x in v))
    return tuple(int(m * v[j]) for j in range(2) for v in u)


def det(X, Y, Z):
    a, b, c = X
    d, e, f = Y
    g, h, i = Z
    return a * (e * i - f * h) + b * (f * g - d * i) + c * (d * h - e * g)


def four(t):
    return [
        t[:3],
        t[3:],
        tuple(t[i] + t[i + 3] for i in range(3)),
        tuple(t[i] - t[i + 3] for i in range(3)),
    ]


def cubic(v):
    f0, top, s, t = [det(*w) for w in zip(*v)]
    if not (f0 and top):
        return None
    U = (f0, (s - t) // 2 - top, (s + t) // 2 - f0, top)
    assert sum(U) == s and sum((-1) ** j * c for j, c in enumerate(U)) == t
    m = gcd(*U) * (1 if f0 > 0 else -1)
    return tuple(i // m for i in U)


def graph(d, disjoint):
    rows = list(map(integer, d["all_currents"]))
    coords = list(map(four, rows))
    valid = {}
    roots = {}
    for t in combinations(range(16), 3):
        p = cubic([coords[i] for i in t])
        if p is None:
            continue
        if p not in roots:
            factor = fmpz_poly(list(p)).factor()[1]
            roots[p] = len(factor) == 1 and factor[0][0].degree() == 3
        if roots[p]:
            valid.setdefault(p, []).append(t)

    for p, ts in valid.items():
        assert p not in disjoint
        disjoint.add(p)
        if len(ts) > 1:
            span = sorted(set(i for t in ts for i in t))
            assert fmpz_mat([rows[i] for i in span]).rank() == 3
    return valid


def relations(r, bases):
    # Contract the unselected edges. Every component with zero total source
    # yields a signed incidence relation on the remaining edges.
    selected = sorted(set(i for t in bases for i in t))
    E = r["original_edges"]
    charges = r["full_balanced_sources"]
    z = list(range(12))
    for j, (a, b) in enumerate(E):
        if j not in selected:
            z = [z[a] if x == z[b] else x for x in z]
    deg = Counter(i for e in E for i in e)
    marked = set(z[i] for i in range(12) if i == 11 or deg[i] == 2)
    comp = sorted(set(z) - marked)
    special = len(selected) - len(comp) > 3
    if special:
        assert r["index"] == 197 and selected == [1, 3, 12, 14]
        h = z[0]
        assert [j for j in range(12) if z[j] == h] == [0, 1, 5, 7, 8]
        assert all(
            sum(charges[j][i] for j in range(12) if z[j] == h) == 0 for i in range(3)
        )
        comp.append(h)
    assert len(comp) == len(selected) - 3
    U = [[int(z[E[j][0]] == h) - int(z[E[j][1]] == h) for j in selected] for h in comp]
    if special:
        assert U == [[1, 1, 1, 1]]
    found = []
    for t in combinations(selected, 3):
        determinant = int(
            fmpz_mat(
                [[a for j, a in zip(selected, row) if j not in t] for row in U]
            ).det()
        )
        assert abs(determinant) <= 1
        if determinant:
            found.append(t)
    assert found == bases
    return selected, U, special


root = (
    Path(__file__).resolve().parents[2] / "explore/circuit-general/twistor-completion"
)


def run(archive=None):
    K = {
        r["index"]: r
        for r in json.loads((root / "kernels.json").read_bytes())
        if r["classification"] == "R1"
        and r["core"] in ("K4", "W4", "W5")
        and any(F(c) for c in r["channels"].values())
    }

    def read(name):
        return json.loads((root / "first" / name).read_bytes())

    data = {r["index"]: r for r in read("first.json")}
    if archive:
        data.update(
            {
                i: json.loads((archive / str(i) / "wheel.json").read_bytes())
                for i in K
                if i not in data
            }
        )
    else:
        data.update(
            {
                r["index"]: r
                for f in ("wheels.json", "wheel_r14.json")
                for r in read(f)
                if r["index"] in K
            }
        )
    assert set(data) == set(K) and len(data) == 196
    totals = Counter()
    fields = set()
    values = []
    cut = []
    graphs = []
    for i in sorted(K):
        found = graph(data[i], fields)
        signs = Counter()
        count = 0
        for p, bases in sorted(found.items()):
            n = len(bases)
            d = int(fmpz_poly(list(p)).discriminant())
            assert d
            signs[n, 1 if d > 0 else -1] += 1
            count += n
            if n > 1:
                S, U, special = relations(K[i], bases)
                cut.append([i, S, U, special])
            values.extend([i, t, p] for t in bases)
        totals.update(signs)
        graphs.append([i, count, len(found)])
    return dict(
        total=len(values),
        distinct=len(fields),
        histogram=sorted([*k, v] for k, v in totals.items()),
        graphs=graphs,
        classes_sha256=digest(sorted(values)),
        cuts=len(cut),
        cuts_sha256=digest(cut),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--archive", type=Path)
    print(json.dumps(run(p.parse_args().archive), indent=1))
