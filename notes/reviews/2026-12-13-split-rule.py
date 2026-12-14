"""Independent prefix cubature checks and original 16-resistance Laplacian controls."""

from pathlib import Path
from hashlib import sha256
from itertools import islice, product
from math import prod
import json, sys
import numpy as np
from flint import nmod_mat

base = (
    Path(__file__).resolve().parents[2]
    / "explore"
    / "circuit-general"
    / "twistor-completion"
)
sys.path.insert(0, str(base / "first"))
from wheel_run import Split, complete, inputs, support


def nodes(s, p):
    v, w = s._data(p)[-2:]
    return list(zip(v.reshape(-1, 6).tolist(), w.tolist()))


def canonical(s, p):
    dims = s.dimensions
    order = []
    for i in sorted(range(len(dims)), key=lambda i: dims[i]):
        k = sum(dims[:i])
        order += range(k, k + dims[i])
    return sorted((tuple(x[k] for k in order), w) for x, w in nodes(s, p))


def moments(data, dims, p):
    # Join two ordinary tables of all degree <=5 powers per prefix coordinate.
    exps = list(product(range(6), repeat=3))

    def tab(k):
        return nmod_mat(
            [
                [
                    prod(x[k + j] ** t[j] for j in range(3)) * (w if not k else 1) % p
                    for x, w in data
                ]
                for t in exps
            ],
            p,
        )

    values = tab(0) * tab(3).transpose()
    count = 0
    for i, a in enumerate(exps):
        for j, b in enumerate(exps):
            t = a + b
            if sum(t) > 10:
                continue
            k = 0
            den = 1
            for d in dims:
                if sum(t[k : k + d]) > 5:
                    break
                for l in range(1, d + 1):
                    den *= l + sum(t[k : k + l])
                k += d
            if k == 6:
                assert int(values[i, j]) * den % p == 1
                count += 1
    return count


def chart(record, r, s, p):
    # Full color currents by the grounded incidence matrix, ignoring the core routing.
    n = 12
    E = record["original_edges"]
    C = list(map(list, r.G.cycle_matrix()))
    source = nmod_mat(record["full_balanced_sources"][:-1], p)
    B = nmod_mat([[int(u == i) - int(v == i) for u, v in E] for i in range(n - 1)], p)
    assert (B * nmod_mat(C, p).transpose()).rank() == 0
    g = [2 + (record["index"] + j * 17) ** 2 % 127 for j in range(10)]
    expected = list(map(int, s.samples(np.asarray([g], dtype=np.int64), p)[0]))
    prefactor = pow(prod(g), 4, p)
    total = [0] * 7
    volume = None
    for x, w in nodes(s, p):
        k = 0
        t = [0] * 16
        for val, chain in zip(g, r.chains):
            h = chain.length - 1
            a = [0] + x[k : k + h] + [1]
            k += h
            inv = pow(val, -1, p)
            for j, e in enumerate(chain.edges):
                t[e] = (a[j + 1] - a[j]) * inv % p
        assert k == 6 and all(t)
        D = nmod_mat(
            [
                [pow(v, -1, p) if j == i else 0 for j in range(16)]
                for i, v in enumerate(t)
            ],
            p,
        )
        L = B * D * B.transpose()
        U = int(L.det()) * prod(t) % p
        assert U and (volume is None or volume == U)
        volume = U
        Y = (D * B.transpose() * L.solve(source)).tolist()
        psi = nmod_mat(
            [
                [C[u][j] * int(Y[j][v]) for j in range(1, 16)]
                for v in range(3)
                for u in range(5)
            ],
            p,
        )
        v = w * int(psi.det()) * pow(t[0], -1, p) % p
        for j, f in enumerate([1] + x):
            total[j] += v * f
    assert expected == [v * prefactor * pow(volume, 5, p) % p for v in total]
    return expected


if __name__ == "__main__":
    cases = inputs()
    kernels = json.loads((base / "kernels.json").read_bytes())
    canonical_data = {}
    tested = set()
    full = {}
    counts = {}
    for i in sorted(support()):
        r = complete.SeriesReduction(*cases[i])
        s = Split(r, 1)
        ds = s.dimensions
        dim = tuple(sorted(ds))
        key = dim.count(2)
        primes = list(islice(complete.primes_for(r), 4))
        for p in primes:
            if (ds, p) in tested:
                continue
            tested.add((ds, p))
            data = canonical(s, p)
            if (dim, p) not in canonical_data:
                canonical_data[dim, p] = data
                n = moments(data, dim, p)
                assert counts.setdefault(key, n) == n
            assert data == canonical_data[dim, p]
        p = primes[i % 4]
        full[i] = [p, s.node_count, chart(kernels[i], r, s, p)]
    print(
        json.dumps(
            dict(
                axes_and_primes=len(tested),
                primes=primes,
                moments_by_triangles=counts,
                graphs=len(full),
                original_determinants=sum(v[1] for v in full.values()),
                sha256=sha256(json.dumps(full).encode()).hexdigest(),
            ),
            indent=2,
        )
    )
