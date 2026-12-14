"""The common five-loop height factor and the individual signs of 31 disks."""

from collections import defaultdict
from functools import reduce
from hashlib import sha256
from itertools import combinations
import json
from math import prod
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from flint import fmpz_mpoly_ctx, fmpz_mat
import networkx as nx
import numpy as np
import sympy as sy
import cube_sign as cs
import disk_map as dm
import fractions5 as fs
import star

ctx = fmpz_mpoly_ctx.get(tuple(f"t{i}" for i in range(15)))
t = ctx.gens()


def det(v, w):
    return v[0] * w[1] - v[1] * w[0]


def edgepoly(r):
    C = r["cycles"]
    edges = r["edges"]
    slots = r["slots"]
    G = nx.Graph(edges)
    J = [[ctx.constant(0) for i in range(2)] for j in range(15)]
    U = ctx.constant(0)
    for cut in combinations(range(15), 5):
        if not fmpz_mat([[row[j] for j in cut] for row in C]).det():
            continue
        H = G.copy()
        H.remove_edges_from(edges[j] for j in cut)
        wt = prod(t[j] for j in cut)
        U += wt
        for i, v in enumerate(slots[:2]):
            path = nx.shortest_path(H, slots[-1], v)
            for a, b in zip(path, path[1:]):
                J[edges.index(sorted([a, b]))][i] += wt * (1 if a < b else -1)
    A = [[ctx.constant(0) for i in range(2)] for v in G]
    for v in G:
        for i in range(2):
            path = nx.shortest_path(G, v, slots[1 - i])
            for a, b in zip(path, path[1:]):
                e = edges.index(sorted([a, b]))
                A[v][i] += t[e] * J[e][i] * (1 if a < b else -1)
    assert all(
        A[a][i] - A[b][i] == t[e] * J[e][i]
        for e, (a, b) in enumerate(edges)
        for i in range(2)
    )
    assert A[slots[2]][0] == A[slots[2]][1]
    Z = [det(J[e], A[a]) for e, (a, b) in enumerate(edges)]
    return U, J, A, Z


def signs(x):
    values = x.coeffs()
    lo, hi, total = int(min(values)), int(max(values)), int(sum(values))
    assert lo * hi > 0
    return [len(x), lo, hi, total]


def geometry(r):
    U, J, A, Z = edgepoly(r)
    assert all(a < b for a, b in r["edges"]) and r["slots"] == [8, 9, 10]
    assert U.total_degree() == 5 and U.content() == 1
    assert all(z.total_degree() == 11 for z in Z)
    assert reduce(lambda x, y: x.gcd(y) if x != 1 else x, Z) == 1
    assert list(map(max, zip(*[z.degrees() for z in Z]))) == [2] * 15
    for v in r["slots"]:
        # Degree two in the two segment variables taken together suffices.
        i, j = [k for k, e in enumerate(r["edges"]) if v in e]
        assert any(a[i] + a[j] == 2 for z in Z for a in z.monoms())
    return U, J, A, Z


def interpolate(p, sg, v):
    singles = [(1,), (2,), (3,)]
    pairs = [(1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1)]
    weights = []
    for row in singles, pairs:
        ext = [tuple(a - 1 for a in xy) for xy in row]
        V = sy.Matrix([[prod(z**k for z, k in zip(xy, E)) for E in ext] for xy in row])
        w = 2 * V.inv()
        assert all(x.is_Integer and abs(x) < 32 for x in w)
        weights.append(np.array(w.tolist(), dtype=np.int64))

    assert len(v) == 3**8 * 6**3 and 0 <= v.min() <= v.max() < p
    stride = 1
    for A in [weights[0]] * 8 + [weights[1]] * 3:
        n = len(A)
        z = A @ v.reshape(-1, n, stride) % p
        v = (z + (z % 2) * p) // 2
        stride *= n
    v = v.ravel() * sg % p
    v[v > p // 2] -= p
    return v


def restore(chains, L, v):
    singles = [chains[j][0][0] for j in range(11) if j not in L]
    marks = [chains[j] for j in sorted(L, key=L.get)]
    assert len(singles) == 8 and len(chains[11]) == 1
    weights = {}
    for idx in np.nonzero(v)[0]:
        a = int(idx)
        exponent = [0] * 15
        for i in singles:
            exponent[i] = a % 3
            a //= 3
        for (i, _), (j, _) in marks:
            exponent[i], exponent[j] = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (2, 0)][
                a % 6
            ]
            a //= 6
        k = chains[11][0][0]
        exponent[k] = 11 - sum(exponent)
        assert a == 0 and 0 <= exponent[k] <= 2
        weights[tuple(exponent)] = int(v[idx])
    assert len(weights) == np.count_nonzero(v)
    return ctx.from_dict(weights)


def grid(r, h, rep, d):
    # The first term uses the first slot's outward downstream flag.
    first = r["terms"][0]
    assert first["j"] == r["id"] and first["flags"][2] == 0
    gen, payload, rep, L, _ = cs.tables(
        dict(r, terms=[first]), rep, h, None, 0, 3 * 1728, section=0, pair_count=288
    )
    C, chains, labels, F, sg = fs.paths(r, rep, h)
    assert labels == L and max(L) < 11 and not any(F[-1])
    assert all(abs(z) <= 1 for row in C for z in row)
    j = next(i for i in L if L[i] == 0)
    e, orientation = chains[j][1]
    assert first["flags"][0] == (e + 1) * orientation
    (d / "generated.h").write_text(gen)
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-march=native",
            "-O3",
            "-I",
            str(d),
            str(cs.here / "height.cpp"),
            "-o",
            str(d / "height"),
        ],
        check=True,
    )
    out = d / "grid.bin"
    for j, p in enumerate(cs.ps):
        subprocess.run([str(d / "height"), str(j), str(out)], input=payload, check=True)
        v = interpolate(p, sg, np.fromfile(out, dtype="<i8"))
        if j == 0:
            v0 = v
        else:
            assert np.array_equal(v0, v)
    W = restore(chains, L, v0)
    assert sum(map(abs, W.coeffs())) < 20000
    report = dict(
        sha256=sha256(v0.astype("<i8").tobytes()).hexdigest(),
        chain_edges=[[k for k, s in path] for path in chains],
        W=signs(W),
        W_increasing=int(W(*range(1, 16))),
        orientation=sg,
    )
    return report


def transported(r, rows, disks):
    # Send each signed one-corner velocity through the full triangle cut.
    for term in r["terms"]:
        j = term["j"]
        if j not in rows:
            continue
        if "flags" in term and not term["flags"][-1]:
            yield j, None, term
            continue
        row = rows[j]
        _, _, E, _, _, v, _ = row
        ((n, mask, marks),) = list(dm.soft.critical(E))
        assert (n, marks) in ((1, 0), (5, 1))
        vertices = [i for i in range(13) if mask >> i & 1]
        total = sy.zeros(18, 2)
        for i in dm.receipt("disk_map")["classes"][str(j)]["disks"]:
            T = disks[i]
            table, G = dm.dual(T)
            maps = list(dm.maps(G, row[-1]))
            z = sum(
                (dm.transport(T, table, y, row, len(maps)) for y in maps),
                sy.zeros(18, 2),
            ) / len(maps)
            total += z
            D = int(sy.ilcm(*(x.q for x in z)))
            W = list(map(int, z * D))
            new = dict(r, edges=list(map(tuple, r["edges"])), terms=[])
            cache = defaultdict(list, {star.signature(nx.Graph(new["edges"])): [new]})
            star.insert(cache, i, E, n, vertices, D, [W])
            (element,) = new["terms"]
            yield j, i, element
        assert dm.compare(E, total - v).is_zero_matrix


def factors(r, term, U, J, A, Z):
    sign = 1 if term["signed_denominator"] > 0 else -1
    if "pair" in term:
        p = sum(e * v * z for e, v, z in zip(term["weights"][-1], t, Z, strict=True))
        return [signs(sign * p)]
    a, b, c = term["flags"]
    x, y = abs(a) - 1, abs(b) - 1
    (vertex,) = set(r["edges"][x]) & set(r["edges"][y])
    area = det(J[x], J[y])
    quotient = area // U
    assert quotient * U == area
    arms = [det(w, A[vertex]) for w in term["vectors"][-1] if any(w)]
    if not c:
        assert len(arms) == 2 and arms[0] == arms[1]
    else:
        assert len(arms) == 1
    return [signs(quotient * sign * (1 if a * b > 0 else -1)), signs(arms[0])]


def main(path, soft_path):
    assert all(sy.isprime(q) and q < 1 << 48 for q in cs.ps)
    sample_bound = 3 * 288 * (384 * 4**5) ** 5
    candidate_bound = 20000 * 3**11
    assert sample_bound + candidate_bound < prod(cs.ps)
    rows = dm.raw(soft_path)
    disks = dm.tri.tri(6)
    reps, G = fs.groups_from(path)
    result = {}
    seen = set()
    individual = {}
    with TemporaryDirectory() as tmp:
        for g in G:
            for r, h in G[g]:
                active = {term["j"] for term in r["terms"] if term["j"] in rows}
                if not active:
                    continue
                k = r["id"]
                assert k in (97, 204, 232)
                geom = geometry(r)
                data = grid(r, h, reps[g], Path(tmp))
                data.update(cotrees=len(geom[0]), rows=[])
                for j, i, term in transported(r, rows, disks):
                    P = factors(r, term, *geom)
                    sign = 1 if prod(v[-1] for v in P) * data["W"][-1] > 0 else -1
                    assert sign == (1 if k == 232 else -1)
                    data["rows"].append(dict(index=j, disk=i, sign=sign, factors=P))
                    seen.add(j)
                    if i is not None:
                        assert i not in individual
                        individual[i] = sign
                assert active <= seen
                result[k] = data
    assert seen == {
        int(j)
        for j, z in dm.receipt("disk_map")["classes"].items()
        if z["cut"] in ("one-1", "one-5")
    }
    assert len(seen) == 24 and len(individual) == 31
    return dict(
        primes=cs.ps,
        sample_bound=sample_bound,
        candidate_bound=candidate_bound,
        negative=sorted(i for i, s in individual.items() if s < 0),
        positive=sorted(i for i, s in individual.items() if s > 0),
        quotients=result,
    )


if __name__ == "__main__":
    print(json.dumps(main(*sys.argv[1:]), indent=2))
