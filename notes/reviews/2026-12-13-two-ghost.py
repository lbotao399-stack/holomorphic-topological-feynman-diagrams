"""Independent face labelling, signed column contraction and marked moments."""

from collections import Counter, defaultdict
from functools import cache
from importlib import import_module
from itertools import product, permutations, combinations, combinations_with_replacement
from math import factorial, prod
from pathlib import Path
import json, sys
from flint import fmpz_mat as Z, fmpq_mat as M, fmpq as Q, fmpz_mpoly_ctx

tri = import_module("2026-12-13-three-ghost")
BASE = tri.BASE
RECORD = BASE / "taxonomy/10d-order-four/lower/two/check.json"
CORES = (
    tuple(combinations(range(4), 2)),
    ((0, 1), (0, 1), (0, 2), (1, 3), (2, 3), (2, 3)),
    ((0, 0), (0, 1), (1, 2), (1, 3), (2, 3), (2, 3)),
)


def configurations(edges):
    # Work with one orientation. Prove all planar rotations isomorphic
    # by fixing the image of one half-edge.
    ends = sum(edges, ())
    options = []
    for bits in product((0, 1), repeat=4):
        cycles = []
        for i, b in enumerate(bits):
            x, y, z = (j for j, v in enumerate(ends) if v == i)
            cycles.append((x, z, y) if b else (x, y, z))
        successor = {a: b for t in cycles for a, b in zip(t, t[1:] + t[:1])}
        remaining = set(range(12))
        faces = []
        while remaining:
            orbit = []
            j = min(remaining)
            while j in remaining:
                orbit.append(j)
                remaining.remove(j)
                j = successor[j ^ 1]
            faces.append(orbit)
        if len(faces) == 4:
            options.append((cycles, faces, successor))
    cycles, faces, S = options[0]

    def maps(T):
        for k in range(12):
            image = {0: k}
            stack = [0]
            for j in stack:
                for i, f in ((j ^ 1, image[j] ^ 1), (S[j], T[image[j]])):
                    if i not in image:
                        image[i] = f
                        stack.append(i)
            assert len(stack) == 12
            if len(set(image.values())) < 12:
                continue
            if all(
                image[i ^ 1] == (image[i] ^ 1) and image[S[i]] == T[image[i]]
                for i in stack
            ):
                yield image

    F = {f: i for i, t in enumerate(faces) for f in t}
    group = [tuple(F[P[t[0]]] for t in faces) for P in maps(S)]
    assert len(set(group)) == len(group)
    for _, _, T in options:
        assert len(list(maps(T))) == len(group)
    for x in permutations(range(4)):
        if x == min(tuple(h[j] for j in x) for h in group):
            yield cycles, [faces[i] for i in x]


@cache
def expand(k, idx):
    edges = []
    parents = []
    for j, (a, b) in enumerate(CORES[k]):
        path = [a] + [4 + i for i, x in enumerate(idx) if x == j] + [b]
        edges.extend(zip(path, path[1:]))
        parents.extend([j] * (len(path) - 1))
    return tuple(edges + [(4, 5)]), tuple(parents)


@cache
def rules(core, h):
    tests = []
    for mask in range(1, 64):
        v = mask.bit_count()
        I = tuple(e for e, (a, b) in enumerate(core) if mask >> a & 1 and mask >> b & 1)
        gap = h * (len(I) - v + 1) + 1 - len(I)
        if I and gap > 0:
            tests.append((I, gap))
    return sorted(tests, key=lambda x: (len(x[0]), -x[1]))


@cache
def profiles(k, idx, leaf):
    core, parent = expand(k, idx)
    out = []
    if any(u == v for u, v in core):
        return out
    tests = rules(core, 5)

    def grow(row, rem):
        a = len(row)
        if a == 8:
            aug = row + (1 + leaf,)
            if all(sum(aug[j] for j in I) >= gap for I, gap in tests):
                out.append(row)
            return
        for i in range(max(0, rem - 4 * (7 - a)), min(4, rem) + 1):
            grow(row + (i,), rem - i)

    grow((), 11 - leaf)
    return out


@cache
def admissible(core):
    C = tri.flow(core, 5, None)[0].transpose().tolist()
    return {
        sum(1 << j for j in x)
        for x in combinations(range(9), 4)
        if Z([C[j] for j in x]).det()
    }


def patterns(k, faces, idx, leaf):
    core, parent = expand(k, idx)
    inc = {j: i for i, t in enumerate(faces) for j in t}
    y = [(inc[2 * j], inc[2 * j + 1]) for j in parent]
    d = [0 if inc[2 * j] == 0 else 1 for j in idx]
    if any(inc[2 * j + a] != 0 for j, a in zip(idx, d)):
        return
    # A bridge is traversed on both sides by a single face. Width tests
    # below discard this kind before we fix the attachment darts.
    for w in profiles(k, idx, leaf):
        if sum(w[j] for j, z in enumerate(y) if 1 not in z) > 3 - leaf:
            continue
        paths = [[] for _ in range(6)]
        label = 6
        axes = {4: 8, 5: 8, 16: 8}
        choices = []
        for j, n in enumerate(w):
            path = paths[parent[j]]
            for _ in range(n):
                axes[label] = j
                path.append(label)
                choices.append(y[j])
                label += 1
            if core[j][1] in (4, 5):
                path.append(core[j][1])
        options = [(d, (1 - leaf, 8, 1, 1))]
        for pair in choices:
            later = []
            for side, remain in options:
                for b, t in enumerate(pair):
                    if remain[t] > 0:
                        nextone = list(remain)
                        nextone[t] -= 1
                        later.append((side + [b], tuple(nextone)))
            options = later
        for side, rem in options:
            assert not any(rem)
            orders = [
                [
                    u
                    for j in t
                    for u in paths[j // 2][:: -1 if j % 2 else 1]
                    if side[u - 4] == j % 2
                ]
                for t in faces
            ]
            long = orders[1]
            for special in ([4, 5] if leaf else [next(u for u in orders[0] if u > 5)]):
                if leaf:
                    D = (9 - special, 16)
                else:
                    z = orders[0].index(special)
                    D = tuple(orders[0][z + 1 :] + orders[0][:z])
                for r in range(8):
                    out = (
                        [16 if leaf else special]
                        + long[r:]
                        + long[:r]
                        + orders[2]
                        + orders[3]
                    )
                    yield w, side, special, D, out, tuple(axes[u] for u in out)


def scan(waves):
    stats = []
    selected = [[] for w in waves]
    before = [0] * len(waves)
    axes = [
        tuple(tuple(j for j, a in enumerate(w) if a == k) for k in range(2))
        for w in waves
    ]
    for k, core in enumerate(CORES):
        cases = list(configurations(core))
        counts = Counter()
        for cycles, faces in cases:
            for idx in combinations_with_replacement(
                sorted(set(j // 2 for j in faces[0])), 2
            ):
                G, _ = expand(k, idx)
                a = admissible(G)
                for leaf in (0, 1):
                    for w, side, s, D, out, labels in patterns(k, faces, idx, leaf):
                        counts[leaf] += 1
                        for j, pair in enumerate(axes):
                            if not all(
                                sum(1 << labels[i] for i in ids) in a for ids in pair
                            ):
                                continue
                            before[j] += 1
                            p = [8] + [u for u, c in zip(labels, waves[j]) if c >= 2]
                            if any(sum(x in I for x in p) < g for I, g in rules(G, 3)):
                                continue
                            selected[j].append(
                                (k, cycles, idx, w, side, leaf, s, D, out)
                            )
        stats.append(
            dict(embeddings=len(cases), direct=counts[0], leaf_halved=counts[1])
        )
    return stats, before, selected


def parity(items):
    return (-1) ** sum(x > y for j, x in enumerate(items) for y in items[j + 1 :])


def marked(spec, wave):
    k, cycles, idx, w, side, leaf, s, D, out = spec
    G, parent = expand(k, idx)
    edges = []
    paths = []
    head = {}
    incident = {}
    new = 6
    for e, (a, b) in enumerate(G[:8]):
        seq = [a, *range(new, new + w[e]), b]
        new += w[e]
        i = parent[e]
        head.setdefault(2 * i, 2 * len(edges))
        paths.append([])
        for u, v in zip(seq, seq[1:]):
            paths[-1].append(len(edges))
            incident.setdefault(u, [None, None])[1] = 2 * len(edges)
            incident.setdefault(v, [None, None])[0] = 2 * len(edges) + 1
            edges.append((u, v))
        head[2 * i + 1] = 2 * len(edges) - 1
    if leaf:
        edges.append((s, 16))
    assert len(edges) == 19
    for v in (4, 5):
        edges.append((16 if leaf and v == s else v, 17))
    labels = {v: 60 + j for j, v in enumerate(out)}
    labels.update({v: 50 + j for j, v in enumerate(D)})
    if leaf:
        labels[s] = 36
    rotation = [[head[j] for j in t] for t in cycles]
    for v in range(4, new):
        a, b = incident[v]
        rotation.append([a, b, labels[v]] if side[v - 4] else [a, labels[v], b])
    if leaf:
        rotation.append([37, 51, 60])
    perm = sum(rotation, [])
    # Targets: 19 tail-head pairs, 11 outputs, then the two input slots.
    order = list(range(38)) + list(range(60, 71)) + [50, 51]
    sign = parity([order.index(j) for j in perm])
    assert sorted(perm) == sorted(order)
    if leaf:
        swap = {50: 51, 51: 50}
        rev = sum(rotation[:-1], []) + [37, 60, 51]
        assert parity([order.index(swap.get(j, j)) for j in rev]) == sign
    paths.append(
        ([18] if leaf and s == 4 else []) + [19, 20] + ([18] if leaf and s == 5 else [])
    )
    axes = {v: c for v, c in zip(out, wave)}
    return G, edges, paths, axes, sign * (1 + leaf)


@cache
def parent_data(G, size):
    edges = []
    new = 6
    for (u, v), h in zip(G, size):
        seq = [u, *range(new, new + h - 1), v]
        new += h - 1
        edges.extend(zip(seq, seq[1:]))
    assert new == 10
    C, Y, _ = tri.flow(
        edges,
        9,
        [[0] * 5 for _ in range(6)]
        + [[int(j == i) for i in range(5)] for j in range(3)],
    )
    ctx = fmpz_mpoly_ctx.get(tuple(f"r{i}" for i in range(13)))
    R = ctx.gens()
    U = [c + y[:3] for c, y in zip(C.transpose().tolist(), Y.tolist())]
    H = [[a * b for a in v[:4] for b in v] for v in U]
    # Eliminate the edge columns in the bordered determinant,
    # using integral row operations on their left nullspace.
    B = Z(H)
    piv = []
    for j in range(28):
        if Z([B.transpose().tolist()[i] for i in piv + [j]]).rank() > len(piv):
            piv.append(j)
    assert len(piv) == 13
    rem = [j for j in range(28) if j not in piv]
    H0 = Z([B.transpose().tolist()[j] for j in piv])
    H1 = Z([B.transpose().tolist()[j] for j in rem])
    coeff = H1 * H0.inv()
    cols = []
    for i, j in product(range(4), repeat=2):
        if (i, j) == (3, 3):
            continue
        a = [ctx.constant(0)] * 28
        for h in range(7):
            a[7 * i + h] = sum(
                (C[j, e] * U[e][h] * R[e] for e in range(13)), ctx.constant(0)
            )
        cols.append(a)
    square = []
    den = 1
    for j, i in enumerate(rem):
        z, d = M([coeff.tolist()[j]]).numer_denom()
        den *= int(d)
        square.append(
            [d * c[i] - sum(z[0, h] * c[y] for h, y in enumerate(piv)) for c in cols]
        )
    p = parity(rem + piv) * int(H0.det()) * tri.det(square, ctx) // den
    assert p
    return C, p, [(tuple(map(int, e)), int(z)) for e, z in p.terms()]


@cache
def fullflow(edges):
    return tri.flow(edges, 17, None)[0]


def reduce(spec, wave, control=False):
    G, edges, paths, axes, sgn = marked(spec, wave)
    C = fullflow(tuple(edges))
    order = sum(paths, [])
    sgn *= parity(order)
    orient = {e: 1 for e in order}
    for e in paths[-1][paths[-1].index(20) :]:
        orient[e] = -1
    blocks = []
    size = []
    selected = []
    cols = []
    retained = []
    for chain in paths:
        count = 0
        for j, e in enumerate(chain):
            v = edges[e][int(orient[e] < 0)]
            if not j or axes.get(v, 2) >= 2:
                retained.append(e)
                blocks.append([])
                count += 1
            else:
                selected.append(order.index(e))
                cols.append(
                    [
                        int(axes[v] == a) * orient[e] * int(C[i, e])
                        for a in (0, 1)
                        for i in range(4)
                    ]
                )
            blocks[-1].append(e)
        size.append(count)
    assert len(blocks) == 13 and len(cols) == 8
    size = tuple(size)
    det = int(Z(cols).det())
    assert abs(det) == 1
    sgn *= det * (-1) ** sum(selected)
    P, p, terms = parent_data(G, size)
    J = Z([[orient[e] * C[i, e] for e in retained] for i in range(4)])
    change = M(J * P.transpose()) * M(P * P.transpose()).inv()
    assert change * M(P) == M(J) and abs(change.det()) == 1
    sgn *= int(change.det())
    if control:
        t = [11 + (4 * j * j + 7 * j) % 37 for j in range(21)]
        B = M([[int(v == l) - int(u == l) for l in range(17)] for v, u in edges])
        D = M([[x / q for x in row] for row, q in zip(B.tolist(), t)])
        L = B.transpose() * D
        Y = D * L.solve(
            M([[int(axes.get(v) == a) for a in range(5)] for v in range(17)])
        )
        cov = M(
            [
                [C[i, j] * Y[j, a] for j in range(1, 21)]
                for a, i in product(range(5), range(4))
            ]
        )
        assert cov.det() * (L.det() * prod(t)) ** 4 / t[0] == sgn // marked(spec, wave)[
            -1
        ] * p(*[sum(t[e] for e in block) for block in blocks])
    return G, size, tuple(map(len, blocks)), sgn, len(terms)


def collect(hits, wave):
    data = defaultdict(Counter)
    used = set()
    total = 0
    for spec in hits:
        k = spec[0], spec[2], spec[5], spec[6]
        G, size, counts, a, n = reduce(spec, wave, k not in used)
        used.add(k)
        data[G, size][counts] += a
        total += n
    return data, total, len(used)


@cache
def terminal(G):
    E = list(map(frozenset, G))
    for j, e in enumerate(E):
        if e in E[:j]:
            a = E.index(e)
            return "parallel", a, j, G[:j] + G[j + 1 :]
    for v in sorted(set.union(*map(set, E))):
        ids = [i for i, e in enumerate(E) if v in e]
        if len(ids) == 2:
            i, j = ids
            H = G[:i] + (tuple(sorted(E[i] ^ E[j])),) + G[i + 1 : j] + G[j + 1 :]
            return "series", i, j, H
    assert len(E) in (6, 9)
    return ("prism" if len(E) == 9 else "tetrahedron"), 0, 0, None


def reduce_scalar(G, p):
    coeff = Q(1)
    while True:
        op, i, j, H = terminal(G)
        if H is None:
            return op, G, p, coeff
        a, b = (p[i], p[j]) if op == "series" else (9 - p[i], 9 - p[j])
        assert a > 0 and b > 0
        coeff *= Q(factorial(a - 1) * factorial(b - 1), factorial(a + b - 1))
        c = p[i] + p[j] - (9 if op == "parallel" else 0)
        assert 0 < c < 9
        p = p[:i] + (c,) + p[i + 1 : j] + p[j + 1 :]
        G = H


def combine(archive):
    B = defaultdict(Counter)
    for (G, size), entries in archive.items():
        terms = parent_data(G, size)[2]
        for counts, n in entries.items():
            if not n:
                continue
            for mon, c in terms:
                w = [a + b for a, b in zip(mon, counts)]
                r = (
                    n
                    * c
                    * prod(
                        factorial(a - 1) // factorial(b - 1) for a, b in zip(w, counts)
                    )
                )
                p = []
                offset = 0
                for t in size:
                    p.append(sum(w[offset : offset + t]))
                    offset += t
                B[G][tuple(p)] += r
    values = Counter()
    num = Counter()
    for G, intg in B.items():
        for p, z in intg.items():
            if not z:
                continue
            assert min(p) > 0 and max(p) < 9 and sum(p) == 36
            op, F, h, coeff = reduce_scalar(G, p)
            if op == "prism":
                h = min(tuple(h[t] for t in phi) for phi in tri.maps(F))
                F = ()
            values[F, h] += Q(z, prod(factorial(x - 1) for x in p)) * coeff
            num[op] += 1
    return num, {k: v for k, v in values.items() if v}


def main():
    record = json.loads(RECORD.read_bytes())
    waves = [r["wave"] for r in record["rows"]]
    stats, before, hits = scan(waves)
    assert stats == record["shapes"]
    data = []
    stats = []
    keys = set()
    for j, (wave, rows) in enumerate(zip(waves, hits)):
        M0, n, c = collect(rows, wave)
        t = dict(
            cotree=before[j],
            reduced=len(rows),
            parents=len(M0),
            signed_groups=sum(sum(bool(z) for z in v.values()) for v in M0.values()),
            monomials=n,
        )
        assert t == record["rows"][j]["counts"]
        num, v = combine(M0)
        keys.update(h for F, h in v if not F)
        stats.append(dict(**t, laplace=c, terminals=dict(num)))
        data.append(v)
    # Read just the required rational table rows.
    archive = json.loads(tri.PERIOD.read_bytes())
    table = {tuple(p): r for p, r in archive["values"] if tuple(p) in keys}
    del archive
    assert set(table) == keys
    sys.path.insert(0, str(BASE / "circuit-general/assembly"))
    from periods import period

    values = []
    for j, parts in enumerate(data):
        a = [Q(0)] * 3
        for (F, h), coef in parts.items():
            v = period(F, h, 9) if F else table[h]
            for k, label in enumerate(("1", "z3", "z5")):
                a[k] += coef * Q(str(v.get(label, "0")))
        row = list(map(str, a))
        assert row == record["rows"][j]["total"], row
        stats[j]["total"] = row
        values.append(a)
    matrix = M(values)
    assert str(matrix.det()) == record["determinant"]
    assert matrix.inv() == M([list(map(Q, r)) for r in record["inverse"]])
    return dict(
        shapes=record["shapes"],
        counts=stats,
        prism_orbits=len(keys),
        determinant=str(matrix.det()),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=1))
