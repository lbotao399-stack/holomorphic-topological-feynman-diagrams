"""Common charges, independent charges and support on the nine side subdivisions."""

from collections import Counter
from functools import cache
from itertools import permutations, combinations, product, combinations_with_replacement
from pathlib import Path
import json
from flint import fmpq as Q, fmpq_mat as M, nmod_mat as N, fmpz
import networkx as nx

HERE = Path(__file__).resolve().parent
DATA = json.loads((HERE.parent / "fiveloop/enum_d3.json").read_bytes())["bulk3"]
INDEX = (82, 83, 84, 94, 95, 96, 144, 170, 185)
PREFIX = (0, 1, 3, 7, 11, 5)
NAMES = ("1", "z3", "z5", "z3*z3", "z7")
P = 2147483647
assert fmpz(P).is_prime()


def geometry(i):
    G = nx.Graph()
    G.add_edges_from(DATA[i]["edges"], marks=())
    assert sorted(DATA[i]["S0"]) == [8, 9, 10, 11]
    for v in range(8, 12):
        a, b = G[v]
        assert a != b and not G.has_edge(a, b)
        G.add_edge(a, b, marks=G[v][a]["marks"] + (v,) + G[v][b]["marks"])
        G.remove_node(v)
    T, U = [set(t) for t in nx.enumerate_all_cliques(G) if len(t) == 3]
    assert not T & U
    single = []
    for A in (T, U):
        marks = [z["marks"] for a, b, z in G.subgraph(A).edges(data=True) if z["marks"]]
        if len(marks) != 1 or len(marks[0]) != 1:
            return
        single.append(marks[0][0])
    outside = set(G) - T - U
    for a, b, z in G.edges(data=True):
        if len(z["marks"]) == 2 and len({a, b} & outside) == 1:
            return dict(single=single, edge=sorted((a, b)), marks=sorted(z["marks"]))


def mod(x):
    return int(x.p) * pow(int(x.q), -1, P) % P


def row(x):
    assert set(x) <= set(NAMES)
    return [Q(str(x.get(k, 0))) for k in NAMES]


@cache
def read(i):
    if i in (83, 94):
        d = json.loads((HERE.parent / f"bulk3-star/graph_{i:03d}.json").read_bytes())
        y, b = d["first_current_coefficients"], d["bare_coefficient"]
    else:
        d = json.loads((HERE / f"current_{i}.json").read_bytes())
        y, b = d["currents"], d["bare"]
    b = row(b)
    Y = [[row(c) for c in e] for e in y]
    assert len(Y) == 16 and all(len(e) == 3 for e in Y) and b[0]
    T = M([sum(e, []) for e in Y])
    D = M([[int(x == j) - int(y == j) for x, y in DATA[i]["edges"]] for j in range(12)])
    assert (D * T).tolist() == [
        [v * (int(j == k) - int(j == 11)) for k in range(8, 11) for v in b]
        for j in range(12)
    ]
    ranks = [T.rank(), M(sum(Y, [])).rank()]
    assert ranks == {83: [7, 4], 94: [8, 3]}.get(i, [8, 5])
    if i in (83, 94):
        assert all(not z[3] for e in Y for z in e)
    return b, Y, ranks


@cache
def A(i):
    return [[[mod(x) for x in z] for z in e] for e in read(i)[1]]


def joint():
    pts = [(i, j) for i in range(6) for j in range(6 - i)]
    out = []
    for label in range(16):
        rows = {
            i: [
                [(a + x * b + y * c) % P for a, b, c in zip(*A(i)[label])]
                for x, y in pts
            ]
            for i in INDEX
        }
        cols = {
            T: [int(N([rows[j][k] for j in T], P).det()) for k in range(21)]
            for T in combinations(INDEX, 5)
        }
        vals = [
            int(N([cols[T] for T in combinations(S, 5)], P).det())
            for S in combinations(INDEX, 7)
        ]
        assert all(vals)
        out.append(vals)
    return out


@cache
def cubic(i, t):
    R = [A(i)[j] for j in t]
    terms = {}
    for sigma in permutations(range(3)):
        sign = (-1) ** sum(x > y for x, y in combinations(sigma, 2))
        for a, b, c in product(range(5), repeat=3):
            v = sign * R[0][sigma[0]][a] * R[1][sigma[1]][b] * R[2][sigma[2]][c]
            k = tuple(sorted((a, b, c)))
            terms[k] = (terms.get(k, 0) + v) % P
    return {k: v for k, v in terms.items() if v}


@cache
def order(degree):
    return {v: i for i, v in enumerate(combinations_with_replacement(range(5), degree))}


def rank(T, degree):
    O = order(degree)
    rows = order(degree - 3)
    assert len(rows) * len(T) >= len(O)
    H = N(len(rows) * len(T), len(O), P)
    n = 0
    for q in T:
        for c in rows:
            for k, a in q.items():
                H[n, O[tuple(sorted(k + c))]] = a
            n += 1
    return H.rank()


def block(T):
    O = order(11)
    H = N(len(O), len(O), P)
    for z, i in O.items():
        k = next(j for j in z if z.count(j) >= 3)
        ix = z.index(k)
        r = z[:ix] + z[ix + 3 :]
        for y, v in T[k].items():
            H[i, O[tuple(sorted(y + r))]] = v
    return int(H.det())


def assignments(shape):
    for g in permutations(INDEX, len(shape)):
        if any(g[i] > g[i + 1] and shape[i] == shape[i + 1] for i in range(len(g) - 1)):
            continue
        if set(g) == {83, 94} or shape[0] == 6 and g[0] in (83, 94):
            continue
        yield g


def verify(shape):
    D = 2 * len(shape) + 1
    cases = []
    for g in assignments(shape):
        if len(g) == 5:
            S = sorted(g, key=lambda i: {94: -1, 83: 1}.get(i, 0))
            r = block([cubic(i, PREFIX[:3]) for i in S])
            assert r, (shape, g)
            cases.append(r)
        else:
            T = [
                cubic(i, q)
                for i, s in zip(g, shape)
                for q in combinations(PREFIX[:s], 3)
            ]
            r = rank(T, D)
            assert r == len(order(D)), (shape, g, r)
            cases.append(r)
    result = dict(labels=shape, cases=len(cases), degree=D, columns=len(order(D)))
    if len(shape) == 5:
        result["determinants"] = cases
    return result


def separates(i, S):
    labels = list(range(12))
    for j, (u, v) in enumerate(DATA[i]["edges"]):
        if j not in S:
            a, b = labels[u], labels[v]
            labels = [a if x == b else x for x in labels]
    return len(set(labels[8:])) == 4


def padding():
    active = {}
    hist = []
    for n in range(5, 9):
        freq = Counter()
        for S in combinations(range(16), n):
            g = tuple(i for i in INDEX if separates(i, S))
            freq[len(g)] += 1
            if n == 6 and len(g) >= 3:
                active[S] = g
        hist.append([n, sorted(freq.items())])
    assert max(j for j, _ in hist[0][1]) == 4
    return hist, active


def nullspace(K):
    H, r = M(K).rref()
    B = H.tolist()[:r]
    cols = [next(j for j, t in enumerate(row) if t) for row in B]
    rows = []
    for i in range(5):
        if i not in cols:
            v = [Q(int(j == i)) for j in range(5)]
            for j, z in zip(cols, B):
                v[j] = -z[i]
            rows.append(v)
    return rows


def paddedcase(S, g):
    N = nullspace([read(i)[0] for i in g])
    if not N:
        return 0
    assert len(N) <= 2
    A, B = N[0], N[-1]
    V = []
    for j in g:
        Y = [M(read(j)[1][i]) for i in S]
        T = (
            [M([[x + h * y for x, y in zip(A, B)]]).transpose() for h in range(4)]
            if len(N) > 1
            else [M([A]).transpose()]
        )
        W = [[(L * w).transpose().tolist()[0] for L in Y] for w in T]
        for I in combinations(range(6), 3):
            V.append([M([z[x] for x in I]).det() for z in W])
    if len(N) == 1:
        assert M(V).rank() == 1
    else:
        interpolation = (
            M([[i**j for j in range(4)] for i in range(4)]).inv().transpose()
        )
        H = (M(V) * interpolation).tolist()
        assert M([[0] * i + h + [0] * (2 - i) for h in H for i in range(3)]).rank() == 6
    return [len(N), M(V).rank()]


def run():
    cases = {i: q for i in range(69, 205) if (q := geometry(i))}
    assert tuple(cases) == INDEX
    cert = dict(
        prime=P, geometry=cases, rank={i: read(i)[2] for i in INDEX}, prefix=PREFIX
    )
    cert["quintic"] = joint()
    hist, active = padding()
    cert["padding"] = hist
    cert["six"] = [[S, g, paddedcase(S, g)] for S, g in active.items()]
    cert["profiles"] = [
        verify(shape)
        for shape in [
            (6, 3),
            (5, 4),
            (5, 3, 3),
            (4, 4, 3),
            (4, 3, 3, 3),
            (3, 3, 3, 3, 3),
        ]
    ]
    return cert


def assemble(root, i):
    from z5_first import CurrentRelations, ROWS, tensor, digest
    import gzip

    f = Path(root) / f"htf{i}"

    def item(name):
        q = f / name
        return json.loads(
            q.read_bytes()
            if q.exists()
            else gzip.decompress((f / (name + ".gz")).read_bytes())
        )

    rel = CurrentRelations(ROWS[i])
    missing = 45 if i == 170 else 47
    assert rel.rank == 33 and len(rel.rows) == 36 and missing in rel.free
    entries = []
    for j in rel.free:
        if j == missing:
            continue
        z = item(f"{j}.done.json")
        meta = item(f"{j}.meta.json")
        assert z["slot"] == j and all(z[k] == v for k, v in meta.items())
        assert digest(item(f"{j}.scalar.json")) == z["scalar_sha256"]
        assert digest(sorted(item(f"{j}.plane.json"))) == z["plane_sha256"]
        assert not z["diagonal_terms"]
        entries.append(z)
    return tensor(i, entries, rel)


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser()
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--graph", type=int, choices=(84, 170, 185))
    args = parser.parse_args()
    assert (args.archive is None) == (args.graph is None)
    result = assemble(args.archive, args.graph) if args.archive else run()
    print(json.dumps(result, indent=1))
