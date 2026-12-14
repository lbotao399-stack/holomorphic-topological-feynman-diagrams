import json
from collections import Counter
from functools import lru_cache
from pathlib import Path
from itertools import combinations

here = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six"
D = json.loads((here / "census/graphs_10.json").read_bytes())
cores = {g["core"]: [(c[0], c[-1]) for c in g["chains"]] for g in D}


def graph(g, m):
    E = []
    start = 10
    for (a, b), l in zip(cores[g], m):
        path = [a] + list(range(start, start + l)) + [b]
        start += l
        E += list(zip(path, path[1:]))
    assert start == 13 and len(E) == 18
    return tuple(sorted(tuple(sorted(e)) for e in E))


@lru_cache(maxsize=16000)
def choose(E):
    if not E:
        return (0, 0, ())
    V = sorted(set(v for e in E for v in e))
    C = {V[0]}
    while True:
        c = C.copy()
        for a, b in E:
            if a in C or b in C:
                C.update((a, b))
        if c == C:
            break
    if len(C) < len(V):
        X = choose(tuple(e for e in E if e[0] in C))
        Y = choose(tuple(e for e in E if e[0] not in C))
        return (X[0] + Y[0], X[1] + Y[1], X[2] + Y[2])
    deg = Counter(v for e in E for v in e)
    for v in V:
        if deg[v] > 2:
            continue
        N = [a + b - v for a, b in E if a == v or b == v]
        H = tuple(e for e in E if v not in e)
        n = len(N)
        if n == 2 and N[0] != N[1]:
            H = tuple(sorted(H + (tuple(sorted(N)),)))
        elif n == 2:
            n = 3
        x, y, path = choose(H)
        return x + n, y, (-v - 1,) + path
    A = []
    for v in V:
        H = tuple(e for e in E if v not in e)
        x, y, path = choose(H)
        A.append((x + len(E), y + len(E) - len(V) + 1, (v,) + path))
    return min(A)


def plan(E):
    deg = Counter(v for e in E for v in e)
    proposals = []
    for g in range(13):
        x, y, path = choose(tuple(e for e in E if g not in e))
        cost = 36 - deg[g] - 2 + x
        proposals.append((cost, y, g, path))
    return min(proposals)


from hashlib import sha256
from math import prod, factorial
from fractions import Fraction as Q
from itertools import product
import sys


def components(V, E):
    unseen = set(V)
    while unseen:
        S = {min(unseen)}
        while True:
            T = S | {x for e in E if S.intersection(e) for x in e}
            if T == S:
                break
            S = T
        unseen -= S
        yield S


def cycles(V, E):
    # Build all even binary subgraphs by recording each failed join.
    piv = {}
    masks = [0]
    for i, (a, b) in enumerate(E):
        r = (1 << a) | (1 << b)
        s = 1 << i
        while r.bit_length() in piv:
            u, v = piv[r.bit_length()]
            r ^= u
            s ^= v
        if r:
            piv[r.bit_length()] = (r, s)
        else:
            masks += [m ^ s for m in masks]
    assert len(masks) == 1 << (len(E) - len(V) + len(list(components(V, E))))
    return [tuple(e for i, e in enumerate(E) if s >> i & 1) for s in masks]


def directional(E, plan):
    number, n, h, d, g, a, tree = plan
    assert tree[g] == -1
    V = set(range(13)) - {g}
    U = tuple(e for e in E if g not in e)
    paths = {}
    for i in V:
        q = set()
        j = i
        while j != g:
            assert j in V and j not in q
            q.add(j)
            j = tree[j]
        paths[i] = q
    assert max(map(len, paths.values())) == d
    count = bits = 0
    for k in V:
        W = {i for i in V if k in paths[i]}
        H = [e for e in U if set(e) <= W]
        assert len(list(components(W, H))) == 1
        count += len(H)
        bits += len(H) + 1 - len(W)
    assert all(paths[i] <= paths[j] or paths[j] <= paths[i] for i, j in U)
    assert (a, h, n) == (
        count,
        bits,
        max(count + sum(v not in {g, b} for e in E for v in e) for b in V),
    )
    sets = cycles(V, U)
    for C in sets:
        deg = Counter(x for e in C for x in e)
        assert all(x == 2 for x in deg.values())
        terms = 1
        cc = 0
        for W in components(deg, C):
            possible = set.intersection(*(paths[v] for v in W))
            # Twice each selected Dirichlet parameter. Denominator 15 per vertex.
            terms *= sum(
                prod(16 - len(paths[k]) if j == k else 1 for j in W) for k in possible
            )
            cc += 1
        assert terms == 15**cc
    return len(sets)


@lru_cache(maxsize=12000)
def sphere(d, r):
    return prod(range(d, d + 2 * r, 2))


@lru_cache(maxsize=8192)
def branch(E, d):
    # Check the unrestricted-index implementation by first fixing the
    # incoming angular exponents and then summing all allowed replacements.
    if not E:
        return Q(1)
    V = {v for a, b, _ in E for v in (a, b)}
    L = list(components(V, [(a, b) for a, b, _ in E]))
    if len(L) > 1:
        return prod(branch(tuple(t for t in E if t[0] in S), d) for S in L)
    v = choose(tuple((a, b) for a, b, _ in E))[2][0]
    if v < 0:
        v = -v - 1
        edges = tuple((a + b - v, n) for a, b, n in E if v in (a, b))
        H = tuple(t for t in E if v not in t[:2])
        (i, m), (j, n) = edges + ((v, 0),) * (2 - len(edges))
        s = Q(0)
        for l in range(min(m, n) + 1):
            if (m - l) % 2 or (n - l) % 2:
                continue
            r = (m - l) // 2
            t = (n - l) // 2
            B = (
                tuple(sorted(H + ((min(i, j), max(i, j), l),)))
                if i != j and len(edges) > 1
                else H
            )
            weight = Q(
                factorial(m) * factorial(n),
                factorial(l)
                * factorial(r)
                * factorial(t)
                * 2 ** (r + t)
                * sphere(d, r + t + l),
            )
            s += weight * branch(B, d)
        return s
    s = Q(0)
    for k in product(*(range(n + 1) if v not in (a, b) else (n,) for a, b, n in E)):
        A = Counter()
        B = Counter()
        H = []
        w = Q(1)
        for (a, b, n), m in zip(E, k):
            w *= comb(n, m)
            A[a] += m
            A[b] += m
            B[a] += n - m
            B[b] += n - m
            if v not in (a, b):
                H.append((a, b, n - m))
        if any(t % 2 for t in A.values()) or any(t % 2 for t in B.values()):
            continue
        for i in V - {v}:
            u, t = A[i] // 2, B[i] // 2
            w *= Q(sphere(1, u) * sphere(d - 1, t), sphere(d, u + t))
        s += w * branch(tuple(H), d - 1)
    return s


def line_test(E, g):
    U = tuple(e for e in E if g not in e)
    V = set(range(13)) - {g}
    tests = cycles(V, U)
    tests = [s for s in tests if s]
    C = max(tests, key=lambda h: (len(h), h))
    cc = len(list(components(set(sum(C, ())), C)))
    T = tuple((a, b, int((a, b) in C)) for a, b in U)
    value = branch(T, 15)
    assert value == Q(15) ** (cc - len(C))
    # Raise one occupied edge by two. Contracting its cycle along
    # the other route leaves a fourth spherical moment.
    H = tuple((a, b, n + 2 * ((a, b) == C[0])) for a, b, n in T)
    raised = branch(H, 15)
    assert raised == value * Q(3, 17)
    return [len(C), cc, str(raised)]


from math import comb


def run(source):
    shifted = source.read_bytes()
    assert (
        sha256(shifted).hexdigest()
        == json.loads((here / "cartan/shift.json").read_bytes())["outputs_sha256"]
    )
    submitted = json.loads((here / "cartan/ball_horn.json").read_bytes())
    totals = Counter()
    raw = 0
    leaders = 0
    hashes = sha256()
    for line, doc in zip(shifted.splitlines(), submitted["rows"], strict=True):
        j, g, m, *_ = json.loads(line)
        assert j == doc[0]
        E = graph(g, m)
        raw += directional(E, doc)
        c, p, r, path = plan(E)
        assert c <= 60 and c < doc[1]
        totals[c, p] += 1
        leaders += 12 * 2**p
        ctrl = line_test(E, r)
        hashes.update(json.dumps([j, c, p, r, path, ctrl]).encode() + b"\n")
    assert sum(totals.values()) == 1293
    return dict(
        census=sum(totals.values()),
        binary_moments=raw,
        charged_tests=2 * 1293,
        profiles=[[*k, v] for k, v in sorted(totals.items())],
        series=leaders,
        sha256=hashes.hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(run(Path(sys.argv[1])), indent=2))
