"""Integrate all original twistor currents by one cotree sum sharing seven prefix moments."""

from argparse import ArgumentParser
from functools import lru_cache
from itertools import combinations
from math import factorial, lcm
from pathlib import Path
from flint import fmpz_mat as Z
from fractions import Fraction as Q
from hashlib import sha256
import gzip, json, sys
import numpy as np
from moments import complete, inputs, gi, First, HERE, setup
from wheel_terms import WheelReduction, indices, period


@lru_cache(maxsize=1)
def scalar_table():
    weights = {}
    denom = 1
    for p in np.ndindex(*(8,) * 5):
        k = 22 - sum(p)
        if not 0 < k < 9:
            continue
        powers = tuple(x + 1 for x in p) + (k,)
        try:
            histo, t = indices(powers[:3], powers[3:], 9)
        except ValueError:
            continue
        raw = dict(period(9, histo))
        assert set(raw) <= {0, 3}
        pair = [raw.get(w, Q(0)) * t for w in (0, 3)]
        denom = lcm(denom, *(x.denominator for x in pair))
        code = sum(v * 9**j for j, v in enumerate(powers))
        weights[code] = pair
    table = np.zeros((9**6, 2), dtype=object)
    ok = np.zeros(9**6, dtype=bool)
    for code, pair in weights.items():
        table[code] = [int(x * denom) for x in pair]
        ok[code] = True
    return table, ok, denom


def scalar_data(wheel):
    assert wheel.core == "K4" and len(wheel.moves) == 4
    table, ok, denom = scalar_table()
    L = factorial(7)
    gamma = np.array([0] + [factorial(j) for j in range(8)], dtype=np.int64)

    def evaluate(powers):
        coeff = np.ones(powers.shape[0], dtype=np.int64)
        rows = list(powers.T)
        for move, i, j in wheel.moves:
            a, b = rows[i], rows[j]
            if move == "parallel":
                a, b = 9 - a, 9 - b
            assert min(a.min(), b.min()) > 0 and (a + b).max() < 9
            coeff *= gamma[a] * gamma[b] * (L // gamma[a + b])
            rows.append(a + b if move == "series" else 9 - a - b)
        code = sum(rows[i] * 9**z for z, i in enumerate(wheel.order))
        assert ok[code].all()
        return table[code] * coeff[:, None]

    return evaluate, denom * L**4


def cotrees(r, s):
    last = np.array(
        [
            [chain.signs[-1] * int(x) for x in r.y0[chain.edges[-1]]]
            for chain in r.chains
        ],
        dtype=object,
    )
    mean = np.zeros((len(r.chains), 3, 7), dtype=object)
    mean[:, :, 0] = last
    for j, (k, v) in enumerate(s.interiors):
        mean[k, :, j + 1] = [-int(z) for z in r.full_sources[v]]
    for omitted in combinations(range(len(mean)), r.n):
        R = Z([list(r.core_cycles[j]) for j in omitted])
        if not R.det():
            continue
        assert abs(R.det()) == 1
        inverse = np.array(
            [[int(x) for x in row] for row in R.inv(integer=True).tolist()],
            dtype=object,
        )
        # Verify unimodular inverse including its sign.
        mat = np.array(R.tolist(), dtype=np.int64).astype(object)
        if (mat @ inverse)[0, 0] == -1:
            inverse = -inverse
        assert np.array_equal(mat @ inverse, np.identity(5, dtype=np.int64))
        yield omitted, inverse @ mean[list(omitted)].reshape(5, 21)


def calculate(index, r, folder):
    g = gi.GeometricPlan(r)
    s = First(r, 1)
    case = folder / str(index)
    header = json.loads((case / "header.json").read_text())
    for k, v in json.loads(json.dumps(setup(r, g, s))).items():
        assert header[k] == v
    payload = gzip.decompress((case / "all.txt.gz").read_bytes())
    assert sha256(payload).hexdigest() == header["numerator_sha256"]
    all_mom = np.array(
        [list(map(int, row.split())) for row in payload.splitlines()], dtype=object
    )
    assert all_mom.shape == (len(g.indices), 7)
    assert np.max(np.abs(all_mom)) <= int(header["bound"])
    active = np.any(all_mom != 0, axis=1)
    powers = g.plan.period_powers(g.exponents[g.indices[active]])
    A = all_mom[active]
    D = header["denominator"]
    legacy = json.loads((HERE.parent / "kernels.json").read_text())[index]
    assert legacy["index"] == index and legacy["original_edges"] == list(
        map(list, r.G.edges)
    )
    assert legacy["full_balanced_sources"] == [
        list(map(int, u)) for u in r.full_sources
    ]
    bare = [Q(legacy["channels"][str(k)]) for k in (0, 3)]
    wheel = WheelReduction(g.plan.core_edges)
    weight, scale = scalar_data(wheel)
    Z0 = np.zeros((5, 3, 2), dtype=object)
    checks = np.zeros((7, 2), dtype=object)
    values = []
    for T, rows in cotrees(r, s):
        X = powers.copy()
        X[:, T] += 1
        assert X.max() < 9 and X.min() > 0
        B = A.T @ weight(X)
        checks += B
        values.append([T, B.tolist()])
        Z0 += (rows.reshape(15, 7) @ B).reshape(5, 3, 2)
    assert len(values) == g.plan.core_spanning_trees
    assert [Q(v, D * scale) for v in checks[0]] == bare
    reduced = np.array(r.C, dtype=np.int64).astype(object).T @ Z0.reshape(5, 6)
    Y = [
        [
            [
                bare[u] * int(r.y0[e][h]) - Q(reduced[e, 2 * h + u], D * scale)
                for u in range(2)
            ]
            for h in range(3)
        ]
        for e in range(16)
    ]
    for v, src in enumerate(r.full_sources):
        for h in range(3):
            for k in range(2):
                assert (
                    sum(
                        (int(i == v) - int(j == v)) * Y[e][h][k]
                        for e, (i, j) in enumerate(r.G.edges)
                    )
                    == int(src[h]) * bare[k]
                )
    digest = sha256(json.dumps(values, separators=(",", ":")).encode()).hexdigest()
    return dict(
        index=index,
        header=header,
        terms=int(active.sum()),
        cotrees=len(values),
        scale=scale,
        cotrees_sha256=digest,
        bare=list(map(str, bare)),
        all_currents=[[list(map(str, pair)) for pair in row] for row in Y],
    )


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("folder", type=Path)
    p.add_argument("index", type=int, nargs="+")
    args = p.parse_args()
    cases = inputs()
    results = []
    for index in args.index:
        r = complete.SeriesReduction(*cases[index])
        record = calculate(index, r, args.folder)
        results.append(record)
        print(
            index,
            record["terms"],
            record["cotrees"],
            record["bare"],
            file=sys.stderr,
            flush=True,
        )
    print(json.dumps(results, indent=1))
