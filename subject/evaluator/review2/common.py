"""Shared helpers for the second review (review2/): paths, graph generators, comparisons."""
import itertools
import random
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
EVAL = HERE.parent
REPO = EVAL.parents[1]
for p in (str(REPO / "code"), str(EVAL), str(REPO / "subject/fast")):
    if p not in sys.path:
        sys.path.insert(0, p)

from htk.graph import Graph  # noqa: E402


def graph(edges):
    return Graph(1 + max(max(e) for e in edges), [tuple(e) for e in edges])


def brute_sparse(nv, edges, k, l):
    for r in range(2, nv + 1):
        for W in itertools.combinations(range(nv), r):
            Ws = set(W)
            m = sum(1 for (a, b) in edges if a in Ws and b in Ws)
            if m > k * r - l:
                return False
    return True


def brute_admissible(nv, edges, D):
    folded = [tuple(e) for e in edges for _ in range(D - 1)]
    return brute_sparse(nv, folded, D, D + 1)


def random_tight(rng, D, n, multi=True):
    """Random connected multigraph, N = Dn+1 edges, nv = (D-1)n+2 (spanning tree + extra edges)."""
    nv, N = (D - 1) * n + 2, D * n + 1
    perm = list(range(nv))
    rng.shuffle(perm)
    E = [(perm[i], perm[rng.randrange(i)]) for i in range(1, nv)]
    seen = {tuple(sorted(e)) for e in E}
    tries = 0
    while len(E) < N:
        a, b = rng.sample(range(nv), 2)
        tries += 1
        if not multi and tuple(sorted((a, b))) in seen and tries < 10000:
            continue
        seen.add(tuple(sorted((a, b))))
        E.append((a, b))
    rng.shuffle(E)
    E = [(b, a) if rng.random() < 0.5 else (a, b) for a, b in E]
    return E


def rand_q(rng, lo=-5, hi=5, den=4):
    return Fraction(rng.randint(lo, hi), rng.randint(1, den))


def rand_lam(rng, nv, H, lo=-5, hi=5, den=4):
    return [[rand_q(rng, lo, hi, den) for _ in range(H)] for _ in range(nv - 1)]


def relabel(edges, lam, H, perm):
    """Vertex relabelling v -> perm[v]; lam (nv-1 non-root rows) -> full rows permuted, root row dropped."""
    nv = 1 + max(max(e) for e in edges)
    full = [list(r) for r in lam] + [[-sum(r[i] for r in lam) for i in range(H)]]
    new = [None] * nv
    for v in range(nv):
        new[perm[v]] = full[v]
    return [(perm[a], perm[b]) for a, b in edges], new[:-1]


def perm_sign(p):
    p, s = list(p), 1
    for i in range(len(p)):
        while p[i] != i:
            j = p[i]
            p[i], p[j] = p[j], p[i]
            s = -s
    return s


def scale(value, c):
    return {k: c * v for k, v in value.items() if c * v}


def same(a, b):
    a = {k: Fraction(v) for k, v in a.items() if v}
    b = {k: Fraction(v) for k, v in b.items() if v}
    return a == b


def fmt(v):
    return "{" + ", ".join("%s: %s" % (k, v[k]) for k in sorted(v)) + "}"
