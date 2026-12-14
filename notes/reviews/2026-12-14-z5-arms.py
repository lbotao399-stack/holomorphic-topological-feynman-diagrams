import json
from itertools import combinations
from importlib import import_module
import networkx as nx

m = import_module("2026-12-14-z5-pair-orbits")
import sys

sys.path.insert(0, str(m.p.d))
v = import_module("v7_spokes")


def topology(row):
    edges = [tuple(e) for e in row["edges"]]
    G = nx.Graph(edges)
    A = {x for x, d in G.degree() if d == 3}
    S = set(G) - A
    if len(A) != 8 or len(S) != 4 or len(edges) != 16:
        return None
    contracted = {}
    for a in A:
        for b in G[a]:
            prev = a
            trace = []
            while b in S:
                trace.append(b)
                (c,) = [x for x in G[b] if x != prev]
                prev, b = b, c
            if a >= b:
                continue
            if (a, b) in contracted:
                return None
            contracted[a, b] = trace
    if len(contracted) != 12:
        return None
    tri = [
        set(t)
        for t in combinations(sorted(A), 3)
        if all(e in contracted for e in combinations(t, 2))
    ]
    if len(tri) != 2 or tri[0] & tri[1]:
        return None
    left, right = tri
    links = [e for e in contracted if set(e) & left and set(e) & right]
    if len(links) != 1:
        return None
    pair = set(links[0])

    def side(L):
        return sorted((a, b) for (a, b) in contracted if {a, b} <= L)

    if max(map(lambda u: len(contracted[u]), side(left))) < 2:
        left, right = right, left
    t = [u for u in side(left) if len(contracted[u]) == 2 and pair.intersection(u)]
    z = [u for u in (side(left) + side(right)) if len(contracted[u]) == 1]
    s = [
        e
        for e in contracted
        if len(contracted[e]) == 1 and len(set(e) & (left | right)) == 1
    ]
    if not (len(t) == len(z) == len(s) == 1):
        return None
    assert S == set(row["S0"])
    return [list(t[0]), list(z[0]), list(s[0])]


from functools import cache
from collections import Counter


@cache
def record(i):
    if i in (78, 132, 153):
        d = json.loads((v.HERE.parent / f"bulk3-star/graph_{i:03d}.json").read_bytes())
        Y, K = d["first_current_coefficients"], d["bare_coefficient"]
    else:
        d = json.loads((v.HERE / f"current_{i}.json").read_bytes())
        Y, K = d["currents"], d["bare"]
    K = m.p.coeff(K)
    A = [m.M([m.p.coeff(row) for row in z]) for z in Y]
    for a in range(12):
        current = sum(
            (
                (int(a == p) - int(a == q)) * x
                for x, (p, q) in zip(A, v.DATA[i]["edges"])
            ),
            m.M(3, 5),
        )
        assert current == m.M(
            [[(int(a == b) - int(a == 11)) * c for c in K] for b in range(8, 11)]
        )
    return (
        A,
        K,
        [
            m.M([a.entries() for a in A]).rank(),
            m.M([v for a in A for v in a.tolist()]).rank(),
        ],
    )


def test(indices, d, labels=None):
    A = [m.dual(record(i)[0], m.convert([]), d) for i in indices]
    fail = []
    for I in labels if labels is not None else combinations(range(16), 3):
        mat = m.N([row for a in A for row in a(I)], m.prime)
        if mat.rank() != mat.ncols():
            fail.append(I)
    return fail


def separated(i, S):
    # Compute every reachable set under complementary edges, truncating at two sources.
    adjacency = [0] * 12
    for j, (a, b) in enumerate(v.DATA[i]["edges"]):
        if j not in S:
            adjacency[a] |= 1 << b
            adjacency[b] |= 1 << a
    for a in range(8, 11):
        work = 1 << a
        seen = 0
        while work:
            bit = work & -work
            seen |= bit
            work = (work | adjacency[bit.bit_length() - 1]) & ~seen
            if work >> 8:
                return False
    return True


def padded(T):
    hist = {}
    proof = []
    for size in (4, 5, 6):
        count = Counter()
        for S in combinations(range(16), size):
            I = tuple(i for i in T if separated(i, S))
            count[len(I)] += 1
            if len(I) <= 2 or size <= 5:
                continue
            K = m.M([record(i)[1] for i in I])
            a = K.rank()
            assert a == min(5, len(I))
            if a < 5:
                H, k = K.rref()
                W = m.convert(H.tolist()[:a])
                for d in (3, 4, 5):
                    X = m.N(
                        [v for i in I for v in m.dual(record(i)[0], W, d)(S)], m.prime
                    )
                    if X.rank() == X.ncols():
                        break
                else:
                    raise AssertionError((I, S))
            else:
                d = 0
            proof.append([S, I, d])
        hist[size] = dict(sorted(count.items()))
    return hist, proof


def main():
    T = {i: q for i, w in enumerate(v.DATA) if (q := topology(w))}
    R = {i: record(i)[2] for i in T}
    first = test(T, 5)
    second = test(T, 6, first)
    low = {
        str(S): sum(m.M([record(i)[0][e].entries() for e in S]).rank() == 3 for i in T)
        for S in second
    }
    assert max(low.values()) <= 4
    histogram, certified = padded(T)
    print(
        json.dumps(
            dict(
                topology=T,
                rank=R,
                fail5=first,
                fail6=second,
                low=low,
                histogram=histogram,
                padding=certified,
            ),
            indent=1,
        )
    )


if __name__ == "__main__":
    main()
