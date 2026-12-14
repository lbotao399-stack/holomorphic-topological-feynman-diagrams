"""Independent five-loop twistor first currents via original spanning trees and K4 cuts."""

import sys, json, gzip
from pathlib import Path
from itertools import combinations, product
from functools import cache
from fractions import Fraction as F
from math import factorial as fac, prod, lcm
from hashlib import sha256
import numpy as np
from flint import nmod_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
EXP = ROOT / "explore"
TW = EXP / "circuit-general/twistor-completion"
sys.path[:0] = [str(EXP / "nonSP/verify/k4_periods"), str(TW)]
from core import checked_cut, orbit
import complete, geometric_interpolation


def compositions(n, k):
    if k == 1:
        yield (n,)
    else:
        for i in range(n + 1):
            for row in compositions(n - i, k - 1):
                yield (i, *row)


@cache
def simplex(L):
    rows = []
    for i in range(3):
        h = L + 4 - 2 * i
        w = F((-1) ** i * h**5, 16 * fac(i) * fac(L + 4 - i))
        for d in compositions(2 - i, L):
            rows.append(([F(2 * x + 1, h) for x in d], w))
    for d in compositions(5, L):
        assert sum(w * prod(v**e for v, e in zip(x, d)) for x, w in rows) == F(
            prod(fac(u) for u in d), fac(L + 4)
        )
    return rows


def mod(x, p):
    return x.numerator * pow(x.denominator, -1, p) % p


@cache
def quadrature(L, p):
    if L == 1:
        return [([1], 1)]
    if L != 2 or pow(15, (p - 1) // 2, p) != 1:
        return [([mod(u, p) for u in v], mod(w, p)) for v, w in simplex(L)]
    from sympy.ntheory import sqrt_mod

    r = sqrt_mod(3 * pow(5, -1, p) % p, p)
    a = pow(2, -1, p)
    out = [
        ([(1 + d) * a % p, (1 - d) * a % p], w * pow(18, -1, p) % p)
        for d, w in ((r, 5), (0, 8), (-r, 5))
    ]
    assert all(
        sum(w * pow(v[0], k, p) for v, w in out) % p == pow(k + 1, -1, p)
        for k in range(6)
    )
    return out


def geometry(G, A, chains, point, p):
    B = nmod_mat(
        [[int(i == a) - int(i == b) for a, b in G.edges] for i in range(11)], p
    )
    C = G.cycle_matrix(tuple(reversed(G.spanning_tree())))
    assert (
        fmpz_mat(
            [[int(i == a) - int(i == b) for a, b in G.edges] for i in range(11)] + C
        ).det()
        > 0
    )
    C = nmod_mat(C, p)
    assert (B * C.transpose()).rank() == 0
    J = nmod_mat(A, p)
    answer = [0] * 7
    nodes = 0
    configs = []
    for chain, y in zip(chains, point):
        block = []
        for xs, w in quadrature(chain.length, p):
            block.append(
                (
                    [(k, int(y) * pow(x, -1, p) % p) for k, x in zip(chain.edges, xs)],
                    [sum(xs[:i]) % p for i in range(1, len(xs))],
                    w,
                )
            )
        configs.append(block)
    for cfg in product(*configs):
        conductance = [0] * 16
        for terms, _, _ in cfg:
            for k, u in terms:
                conductance[k] = u
        D = nmod_mat(
            [[int(v) * z for v, z in zip(row, conductance)] for row in B.tolist()], p
        )
        L = D * B.transpose()
        Y = (D.transpose() * L.inv() * J).tolist()
        U = int(L.det()) * pow(prod(conductance), -1, p) % p
        V = nmod_mat(
            [
                [int(c) * int(y[h]) for c, y in zip(row, Y)]
                for h in range(3)
                for row in C.tolist()
            ],
            p,
        )
        W = nmod_mat([[1] * 16] + V.tolist(), p)
        value = (
            int(W.det())
            * pow(U, 5, p)
            * pow(prod(point), 4, p)
            * pow(sum(pow(v, -1, p) for v in point), -1, p)
            * prod(w for _, _, w in cfg)
            % p
        )
        for j, v in enumerate([1] + [z for _, P, _ in cfg for z in P]):
            answer[j] += value * v
        nodes += 1
    return [z % p for z in answer], nodes


def read(i, G, A, archive):
    r = complete.SeriesReduction(G, A)
    g = geometric_interpolation.GeometricPlan(r)
    ex = g.exponents[g.indices]
    folder = archive / str(i)
    h = json.loads((folder / "header.json").read_text())
    data = gzip.decompress((folder / "all.txt.gz").read_bytes())
    assert sha256(data).hexdigest() == h["numerator_sha256"]
    assert (
        sha256(np.array(g.codes, dtype=np.int64).tobytes()).hexdigest()
        == h["codes_sha256"]
    )
    m = np.array(
        [list(map(int, row.split())) for row in data.splitlines()], dtype=object
    )
    assert m.shape == (len(ex), 7) and max(abs(z) for z in m.flat) <= int(h["bound"])
    assert prod(h["primes"]) > 2 * int(h["bound"])
    keep = np.any(m != 0, axis=1)
    ex, m = ex[keep], m[keep]
    checks = []
    for u, p in enumerate(h["primes"]):
        point = [1 + ((j + 7) ** 3 + i * (u + 2)) % 101 for j in range(10)]
        v, n = geometry(G, A, r.chains, point, p)
        mono = np.ones(len(ex), dtype=np.int64)
        for e, y in enumerate(point):
            mono = (mono * np.array([pow(y, a, p) for a in range(5)])[ex[:, e]]) % p
        calculated = [
            int(sum(mono * m[:, j])) * pow(h["denominator"], -1, p) % p
            for j in range(7)
        ]
        assert v == calculated, (v, calculated)
        checks.append(dict(prime=p, point=point, nodes=n, values=v))
    return r.chains, h, 4 - ex + np.array([k.length for k in r.chains]), m, checks


def merge(chains):
    edges = {
        j: tuple(sorted((c.vertices[0], c.vertices[-1]))) for j, c in enumerate(chains)
    }
    steps = []
    while len(edges) > 6:
        for v in reversed(sorted(set(z for e in edges.values() for z in e))):
            ids = [i for i, e in edges.items() if v in e]
            if len(ids) == 2:
                a, b = ids
                merged = tuple(sorted([sum(edges[a]) - v, sum(edges[b]) - v]))
                dual = False
                break
        else:
            a, b = next(
                (i, j)
                for i, j in combinations(reversed(edges), 2)
                if edges[i] == edges[j]
            )
            merged = edges[a]
            dual = True
        assert merged[0] != merged[1]
        del edges[a], edges[b]
        edges[10 + len(steps)] = merged
        steps.append((dual, a, b))
    reverse = {uv: j for j, uv in edges.items()}
    vs = sorted(set(z for e in edges.values() for z in e))
    assert len(vs) == 4
    return steps, [reverse[x] for x in combinations(vs, 2)]


@cache
def lookup():
    rows = {}
    D = 1
    for a in product(range(1, 9), repeat=5):
        x = 27 - sum(a)
        if not 0 < x < 9:
            continue
        y = (*a, x)
        if any(
            y[i] + y[j] + y[k] <= 9
            for i, j, k in ((0, 1, 3), (0, 2, 4), (1, 2, 5), (3, 4, 5))
        ):
            continue
        prefactor = F(prod(fac(v - 1) for v in y), fac(8))
        pair = [v * prefactor for v in checked_cut(orbit(y))]
        D = lcm(D, *(x.denominator for x in pair))
        code = sum((y[j] - 1) * 8**j for j in range(6))
        rows[code] = pair
    table = np.zeros((8**6, 2), dtype=object)
    ok = np.zeros(8**6, dtype=bool)
    for j, pair in rows.items():
        table[j] = [int(x * D) for x in pair]
        ok[j] = True
    return table, ok, D


def transfers(G, A, chains):
    M = fmpz_mat(
        [[int(i == a) - int(i == b) for a, b in G.edges] for i in range(11)]
    ).tolist()
    A = fmpz_mat(A)
    basis = [(k, j) for k, c in enumerate(chains) for j in range(1, c.length)]
    for cuts in combinations(range(10), 5):

        def solve(k=-1, j=-1):
            omitted = {chains[z].edges[j if z == k else -1] for z in cuts}
            good = sorted(set(range(16)) - omitted)
            B = fmpz_mat([[row[i] for i in good] for row in M])
            if not B.det():
                return None
            sol = B.solve(A, integer=True)
            assert B * sol == A
            ans = np.zeros((16, 3), dtype=np.int64)
            ans[good] = np.array(sol.tolist(), dtype=np.int64)
            return ans

        base = solve()
        if base is None:
            continue
        maps = np.zeros((16, 3, 7), dtype=np.int64)
        maps[:, :, 0] = base
        for l, (k, j) in enumerate(basis, 1):
            if k in cuts:
                maps[:, :, l] = solve(k, j - 1) - solve(k, j)
        yield cuts, maps.reshape(48, 7)


def integrate(G, A, chains, powers, moment, h):
    steps, slots = merge(chains)
    table, ok, D = lookup()
    denom = D * h["denominator"] * fac(7) ** 4
    Y = np.zeros((48, 2), dtype=object)
    bare = np.zeros(2, dtype=object)
    gamma = np.array([1] + [fac(z) for z in range(8)], dtype=np.int64)
    count = 0
    for cuts, maps in transfers(G, A, chains):
        data = powers.T.copy()
        data[list(cuts)] += 1
        assert data.min() > 0 and data.max() < 9
        coeff = np.ones(data.shape[1], dtype=np.int64)
        rows = list(data)
        for dual, i, j in steps:
            a, b = rows[i], rows[j]
            if dual:
                a, b = 9 - a, 9 - b
            assert (a + b).max() <= 8
            coeff *= gamma[a] * gamma[b] * (fac(7) // gamma[a + b])
            rows.append(9 - a - b if dual else a + b)
        key = sum((rows[j] - 1) * 8**u for u, j in enumerate(slots))
        assert ok[key].all()
        value = moment.T @ (coeff[:, None] * table[key])
        bare += value[0]
        Y += maps @ value
        count += 1

    def pair(y):
        return [str(F(v, denom)) for v in y]

    return dict(
        cotrees=count,
        bare=pair(bare),
        all_currents=[[pair(y) for y in x] for x in Y.reshape(16, 3, 2)],
    )


def main():
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("archive", type=Path)
    parser.add_argument("indices", type=int, nargs="*")
    args = parser.parse_args()
    targets = args.indices or [56, 58, 60, 61, 62, 63]
    checks = {r["index"]: r for r in json.loads((TW / "first/first.json").read_text())}
    cases = {
        i: (G, A)
        for f, i, G, A in complete.input_cases()
        if f == "twistor" and i in targets
    }
    for i in targets:
        G, A = cases[i]
        chains, h, powers, m, geometry_checks = read(i, G, A, args.archive)
        result = integrate(G, A, chains, powers, m, h)
        if i in checks:
            expected = checks[i]
        else:
            expected = json.loads((args.archive / str(i) / "channels.json").read_text())
        assert expected["header"] == h and expected["terms"] == len(m)
        assert all(result[k] == expected[k] for k in result)
        print(i, result["bare"], result["cotrees"], file=sys.stderr, flush=True)
        currents = result.pop("all_currents")
        print(
            json.dumps(
                dict(
                    index=i,
                    geometry=geometry_checks,
                    current_sha256=sha256(json.dumps(currents).encode()).hexdigest(),
                    **result
                )
            ),
            flush=True,
        )


if __name__ == "__main__":
    main()
