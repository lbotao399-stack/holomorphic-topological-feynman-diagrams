"""Independent one-input square at order four by rooted dual trees."""

from pathlib import Path
from itertools import product, permutations, combinations
from collections import defaultdict, Counter
from math import factorial, prod, lcm
from hashlib import sha256
from operator import itemgetter
from functools import cache
from fractions import Fraction
import json, sys
from flint import fmpz_mpoly_ctx, fmpz_mat, fmpq

TOP = Path(__file__).resolve().parents[2]
CG = TOP / "explore/circuit-general"
sys.path[:0] = [str(CG / "high-four/lifts"), str(CG / "assembly")]
from chart import system, current_minor, skeletons, record
from minor import columns
import periods

A = fmpz_mpoly_ctx.get(tuple("u" + str(i) for i in range(13)))
B = fmpz_mpoly_ctx.get(tuple("w" + str(i) for i in range(9)))
Q3 = [[0] * 3] * 6 + [[1, 0, 0], [0, 1, 0], [0, 0, 1], [-1] * 3]


def sign(L):
    return (-1) ** sum(x > y for i, x in enumerate(L) for y in L[i + 1 :])


def allrows():
    for j, s in enumerate(skeletons()):
        if max(s[0]) > 3:
            continue
        degrees, pairs, mult, automorphisms, _ = s
        # Four extra sites on nine labelled chains, sorted within each bundle.
        assert len(degrees) == 6
        slots = [idx for idx, m in enumerate(mult) for _ in range(m)]
        tests = []
        for k in range(2, 6):
            for V in combinations(range(6), k):
                inside = tuple(i for i in slots if set(pairs[i]) <= set(V))
                tests.append((inside, 3 * (k - 1) - 1))
        possible = []
        for p in combinations(range(12), 4):
            count = Counter(e - r for r, e in enumerate(p))
            lengths = [1 + count[i] for i in range(9)]
            if max(lengths) > 3:
                continue
            row = tuple(
                tuple(lengths[k] for k, t in enumerate(slots) if t == e) for e in range(len(pairs))
            )
            if any(tuple(sorted(L)) != L for L in row):
                continue
            if any(tuple(row[t] for t in a) < row for _, a in automorphisms):
                continue
            if any(
                sum(3 * len(row[i]) - sum(row[i]) for i in set(inside)) > bound
                for inside, bound in tests
            ):
                continue
            possible.append(row)
        for row in sorted(possible):
            yield record(3, 0, j, s, row)


def edge_data(g):
    E = [e for c in g["chains"] for e in zip(c, c[1:])]
    groups = [list(y - 6 for y in c[1:-1]) for c in g["chains"]]
    x = A.gens()
    # final segment = total minus earlier pieces
    time = []
    for i, S in enumerate(groups):
        v = [x[9 + a] for a in S]
        time.extend(v + [x[i] - sum(v)])
    return E, groups, time


def ribbon(E):
    # Start with all ten cubic flag lists including the four remaining insertions.
    rings = [[] for _ in range(10)]
    for i, (u, v) in enumerate(E):
        rings[u].append(2 * i)
        rings[v].append(2 * i + 1)
    for i in range(4):
        rings[6 + i].insert(1, 26 + i)
    chi = sign(sum(rings, []))
    for flips in product([0, 1], repeat=10):
        sigma = list(range(30))
        for f, row in zip(flips, rings):
            i, j, k = row[:: 1 - 2 * f]
            sigma[i], sigma[j], sigma[k] = j, k, i
        unseen = set(range(30))
        sides = []
        while unseen:
            cycle = []
            d = min(unseen)
            while d in unseen:
                unseen.remove(d)
                cycle.append(d)
                d = sigma[d ^ 1 if d < 26 else d]
            sides.append(cycle)
        if sorted(sum(d >= 26 for d in c) for c in sides) == [0, 0, 0, 2, 2]:
            yield chi * (-1) ** sum(flips), sorted(sides, key=lambda c: sum(d >= 26 for d in c))


def trees(E):
    for S in combinations(range(13), 4):
        adj = [{i} for i in range(10)]
        for i, (x, y) in enumerate(E):
            if i in S:
                continue
            if y in adj[x]:
                break
            other = adj[x] | adj[y]
            for v in other:
                adj[v] = other
        else:
            assert len(adj[0]) == 10
            yield S


def weight(E, time):
    # Root both dual trees away from their special external words.
    basis = [(S, prod(time[i] for i in S)) for S in trees(E)]
    total = A.constant(0)
    count = 0
    for fac, F in ribbon(E):
        count += 2
        owner = {d: j for j, row in enumerate(F) for d in row}
        qs = [[d - 26 for d in row if d >= 26] for row in F[3:]]
        sums = [A.constant(0), A.constant(0)]
        for S, v in basis:
            # Find the first and last incident edges on the unique path from face 3 to face 4.
            adj = [{} for _ in range(5)]
            for i in S:
                a, b = owner[2 * i], owner[2 * i + 1]
                adj[a][b] = 2 * i
                adj[b][a] = 2 * i + 1
            prev = {3: None}
            todo = [3]
            while todo:
                a = todo.pop()
                for b in adj[a]:
                    if b not in prev:
                        prev[b] = a
                        todo.append(b)
            assert len(prev) == 5
            b = 4
            while prev[b] != 3:
                b = prev[b]
            for j, e in enumerate([adj[3][b], adj[4][prev[4]]]):
                seq = F[3 + j]
                after = seq[seq.index(e) + 1 :] + seq[: seq.index(e)]
                first = next(z - 26 for z in after if z >= 26)
                sums[j] += v if first == qs[j][0] else -v
        total -= 12 * fac * sign(sum(qs, [])) * sums[0] * sums[1]
    return total, count


def compress(W, P, groups):
    # Integrate both factors on unit fraction simplices. Exponents of the
    # total variables receive the powers of every earlier piece.
    def split(R):
        D = defaultdict(dict)
        for b, c in R.terms():
            key = tuple(map(int, b[9:]))
            j = tuple(int(b[i]) + sum(key[t] for t in S) for i, S in enumerate(groups))
            D[key][j] = int(c)
        return {k: B.from_dict(v) for k, v in D.items()}

    D, E = map(split, [W, P])
    scale = factorial(8) ** 4
    acc = B.constant(0)
    for a, d in D.items():
        sec = B.constant(0)
        for b, e in E.items():
            k = tuple(x + y for x, y in zip(a, b))
            s, u = divmod(
                scale * prod(factorial(x) for x in k),
                prod(factorial(len(h) + sum(k[t] for t in h)) for h in groups),
            )
            assert not u
            sec += e * s
        acc += d * sec
    return scale, acc * B.from_dict({tuple(map(len, groups)): 1})


def evaluate(i, g):
    E, G, T = edge_data(g)
    W, count = weight(E, T)
    if not W:
        return count, None
    model = system(dict(edges=E), Q3)
    P = current_minor.numerator(model[0], Q3, model[1], edge_times=T, determinant=columns)
    t = [1 + ((29 * j + 17 * i + 3) ** 3 % 53) for j in range(13)]
    args = []
    pos = 0
    for h in G:
        args.append(sum(t[pos : pos + 1 + len(h)]))
        pos += 1 + len(h)
    args.extend(t[j] for j, e in enumerate(E) if e[1] >= 6)
    assert int(P(*args)) == current(E, t, Q3)
    return count, compress(W, P, G)


def current(E, T, Q):
    # Grounded conductance solve, reverse greedy tree, last resistance omitted.
    v = len(Q) - 1
    H = fmpz_mat([[int(x == k) - int(y == k) for k in range(v)] for x, y in E])
    # Choose the last independent set of rows.
    ix = []
    for i in reversed(range(len(E))):
        if fmpz_mat([H.tolist()[j] for j in ix + [i]]).rank() > len(ix):
            ix.append(i)
    rest = [i for i in range(len(E)) if i not in ix]
    D = (
        -fmpz_mat([H.tolist()[j] for j in rest]) * fmpz_mat([H.tolist()[j] for j in ix]).inv()
    ).numer_denom()
    assert D[1] == 1
    C = [[0] * len(E) for _ in rest]
    for r, i in enumerate(rest):
        C[r][i] = 1
        for j, e in enumerate(ix):
            C[r][e] = int(D[0][r, j])
    if fmpz_mat(H.transpose().tolist() + C).det() < 0:
        C[-1] = [-z for z in C[-1]]
    m = lcm(*T)
    A = fmpz_mat([[int(z) * m // t for z in row] for row, t in zip(H.tolist(), T)])
    K = H.transpose() * A
    U, j = divmod(int(K.det()) * prod(T), m**v)
    assert not j and U > 0
    Y = (A * K.inv() * fmpz_mat(Q[:-1]) * U).numer_denom()
    assert Y[1] == 1 and H.transpose() * Y[0] == U * fmpz_mat(Q[:-1])
    R = [
        [int(a) * int(b) for a, b in zip(c[:-1], u[:-1])]
        for u in Y[0].transpose().tolist()
        for c in C
    ]
    p, j = divmod(int(fmpz_mat(R).det()), T[-1] * U ** (len(R) - 4))
    assert not j
    return p


def controls(E, i):
    t = [2 * (1 + (23 + 37 * i + 29 * j * j) % 61) for j in range(13)]
    src = current(E, t, Q3)
    if not src:
        t = [3 * (1 + (7 + i * j + 13 * j**3) % 101) for j in range(13)]
        src = current(E, t, Q3)
    if not src:
        return []
    choices = list(trees(E))
    out = []
    _, r0 = next(ribbon(E))
    owner = {d: j for j, row in enumerate(r0) for d in row}

    def assignment(S, omit):
        active = set(S)
        done = {omit}
        darts = {}
        while active:
            h = next(j for j in active if (owner[2 * j] in done) ^ (owner[2 * j + 1] in done))
            d = 2 * h + int(owner[2 * h] in done)
            darts[owner[d]] = d
            done.add(owner[d])
            active.remove(h)
        return darts

    for a, b in [(0, 0), (1, -1), (-1, 1)]:
        s1 = assignment(choices[a], 4)
        s2 = assignment(choices[b], 3)
        slots = [s1[r] for r in range(4)] + [s2[r] for r in (0, 1, 2, 4)]
        labels = []
        for r, d in [(3, slots[3]), (4, slots[7])]:
            cycle = r0[r]
            start = cycle.index(d)
            labels.extend(x - 26 for x in cycle[start + 1 :] + cycle[:start] if x >= 26)
        qperm = [labels.index(j) for j in range(4)]
        Q = [[0] * 5 for _ in range(6)]
        Q.extend(
            [[0, 0, 1, 0, 0], [0, 0, 0, 1, 0], [0, 0, 0, 0, 1], [-4, -4, -1, -1, -1]][j]
            for j in qperm
        )
        Q.extend([[1, 0, 0, 0, 0]] * 4 + [[0, 1, 0, 0, 0]] * 4)
        full = E.copy()
        time = t.copy()
        pointers = list(range(len(E)))
        if min(time[j] for j in range(13)) <= 2:
            time = [3 * x for x in time]
            parent = src * 3**15
        else:
            parent = src
        for j, d in enumerate(slots):
            old = pointers[d // 2]
            x, y = full[old]
            full[old] = (x, 10 + j)
            full.append((10 + j, y))
            pointers[d // 2] = 13 + j
            time.append(time[old] - 1)
            time[old] = 1
        pairs = []
        for j in range(18):
            if j < 6:
                # The old edge order at a trivalent is preserved, even after appending.
                for k, (x, y) in enumerate(E):
                    if x == j:
                        pairs.append(2 * k)
                    if y == j:
                        pairs.append(2 * pointers[k] + 1)
            else:
                pairs.extend(
                    [
                        2 * next(k for k, (x, y) in enumerate(full) if y == j) + 1,
                        42 + j - 6,
                        2 * next(k for k, (x, y) in enumerate(full) if x == j),
                    ]
                )
        chi0 = []
        for j in range(10):
            row = [2 * k + int(y == j) for k, (x, y) in enumerate(E) if j in (x, y)]
            if j >= 6:
                row.insert(1, 26 + j - 6)
            chi0.extend(row)
        fullsign = sign(pairs) * sign(chi0) * (-1) ** sum(slots)
        value = current(full, time, Q)
        assert fullsign * value == -parent
        out.append(value)
    return out


@cache
def family(edges):
    # Determine all twelve maps by permuting the six vertices directly.
    maps = []
    for p in permutations(range(6)):
        E = [tuple(sorted([p[x], p[y]])) for x, y in periods.PRISM]
        if set(E) == set(edges):
            maps.append(itemgetter(*(edges.index(r) for r in E)))
    assert len(maps) == 12
    return maps


def labels():
    with open(CG / "assembly/tables/prism_q9.json") as fh:
        data = fh.read()
    i = data.index('"values": [') + len('"values": [')
    reader = json.JSONDecoder()
    while data[i] == "[":
        (k, v), i = reader.raw_decode(data, i)
        yield bytes(k), tuple(fmpq(v.get(t, "0")) for t in ("1", "z3", "z5"))
        if data[i] == "]":
            break
        assert data[i : i + 2] == ", "
        i += 2


def integral(g, p, table):
    denom, poly = p
    edges = tuple((c[0], c[-1]) for c in g["chains"])
    out = [fmpq(0) for _ in range(3)]
    if g["core"] == "prism":
        group = family(edges)
        agg = Counter()
        for b, c in poly.terms():
            t = tuple(int(x) + 1 for x in b)
            agg[bytes(min(m(t) for m in group))] += int(c)
        for k, w in agg.items():
            for j, v in enumerate(table[k]):
                out[j] += v * w
    else:
        for b, c in poly.terms():
            v = periods.period(edges, [int(x) + 1 for x in b], 9)
            for j, lab in enumerate(("1", "z3", "z5")):
                x = v.get(lab, 0)
                out[j] += fmpq(x.numerator, x.denominator) * int(c)
    return [x / (denom * g["aut"]) for x in out]


def verify():
    from networkx import Graph
    from networkx.algorithms.isomorphism import GraphMatcher

    reference = json.loads(
        (TOP / "explore/taxonomy/10d-order-four/lower/single/result.json").read_text()
    )
    table = dict(labels())
    out = []
    total = [fmpq(0)] * 3
    ncheck = 0
    count = 0
    for i, g in enumerate(allrows()):
        row = reference["rows"][i]
        E, G, T = edge_data(g)
        graph = Graph(E)
        assert tuple(row["lengths"]) == g["lengths"] and row["skeleton"] == g["sk"]
        assert (
            row["divisor"]
            == g["aut"]
            == sum(1 for _ in GraphMatcher(graph, graph).isomorphisms_iter())
        )
        n, q = evaluate(i, g)
        assert n == row["choices"]
        if not q:
            assert row["value"] == ["0"] * 3 and not n
            continue
        values = integral(g, q, table)
        assert list(map(str, values)) == row["value"]
        assert row["scalar"] == len(q[1])
        total = [x + y for x, y in zip(total, values)]
        check = controls(E, i)
        assert len(check) == 3
        digest = sha256(json.dumps(check, separators=(",", ":")).encode()).hexdigest()
        count += len(q[1])
        ncheck += len(check)
        out.append(
            dict(
                parent=i,
                divisor=g["aut"],
                choices=n,
                trees=sum(1 for _ in trees(E)),
                sign_controls=digest,
                scalar=len(q[1]),
                triple=list(map(str, values)),
            )
        )
    assert len(reference["rows"]) == i + 1 == 50 and ncheck == 96
    assert list(map(str, total)) == reference["total"]
    a0, a3, a5 = [Fraction(str(x)) for x in total]
    upper = sum(Fraction(1, j**3) for j in range(1, 6)) + Fraction(1, 50)
    assert not a5 and a3 > 0 and a0 + a3 * upper < 0
    return dict(
        parents=i + 1,
        active=len(out),
        controls=ncheck,
        terms=count,
        powers=["1", "zeta3", "zeta5"],
        total=list(map(str, total)),
        rows=out,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
