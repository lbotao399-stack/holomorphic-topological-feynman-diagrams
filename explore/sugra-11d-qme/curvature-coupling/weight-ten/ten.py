"""Absolute planar chains and the two new origin rows at weight ten."""
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
from tempfile import TemporaryDirectory
import argparse
import json
import subprocess
import sys

support = Path(__file__).resolve().parents[1] / "even-weights/support"
sys.path.insert(0, str(support))
from check import partitions, coefficient


def dimension(parts, b, mark):
    size = sum((t // 2 if t % 2 else t // 2 + 2) for t in parts)
    shift, rem = divmod(size - 2*b - mark, 5)
    assert rem == 0
    trace = Counter()
    for p in permutations(range(5)):
        sign = (-1) ** sum(a > v for i, a in enumerate(p) for v in p[i+1:])
        w = (shift + (i < 2)*b + (i == 0)*mark + p[i] - i for i in range(5))
        trace[tuple(sorted(w, reverse=True))] += sign
    return sum(z * coefficient(parts, w) for w, z in trace.items() if z), shift


def profiles(n):
    for b in range(2*n):
        for u in partitions(2*n-1-b, 1):
            parts = tuple(i+1 for i in u)
            m, h = dimension(parts, b, n == 4)
            if m:
                q = n + len(parts) - 11 - b
                assert h >= 0 and 2*h == 12-n+q-sum(t%2 for t in parts)
                assert parts[-1] <= 7 and b <= 3
                yield (q, b, m, *(parts.count(i) for i in range(2, 8)))


def rank_source(n, prime):
    """Adapt the original exact evaluator in memory without changing the earlier code."""
    source = (support / "rank.cpp").read_text()

    def change(old, new):
        nonlocal source
        assert source.count(old) == 1, old
        source = source.replace(old, new)

    change("const int P=104729;", f"const int P={prime};")
    change("h=(7+q-x)/2;", f"h=({12-n}+q-x)/2;")
    change("q=5;q>=-7", "q=0;q>=-8")
    change("if(q!=5)", "if(!previous.empty())")
    if n == 4:
        # Add one lower index in the first list. The extra factor z=e1
        # requires one additional 1 in this list, even after differentiation.
        change("p.h+(i<2?p.b:0)", "p.h+(i<2?p.b:0)+(i==0)")
        change("assert(v.size()==p.h);", """
            if(j==0){
                auto [x,y]=v.back(); v.pop_back(); G.a[x][y]=6;
            }
            assert(v.size()==p.h);""")
        change("l%8==r/8%8", "l%8==1+r/8%8")
        change("e%8!=f/8", "e%8!=1+f/8")
    return source


def row(n, prime):
    types = list(profiles(n))
    data = ''.join(' '.join(map(str, r)) + '\n' for r in types)
    with TemporaryDirectory() as d:
        src, exe = Path(d)/"rank.cpp", Path(d)/"rank"
        src.write_text(rank_source(n, prime))
        subprocess.run(["g++", "-O3", "-ftrapv", "-std=c++17", src, "-o", exe], check=True)
        ranks = subprocess.check_output([exe], input=data, text=True)
    incoming = dict(tuple(map(int, r.split())) for r in ranks.splitlines())
    counts = []
    for q in range(-8, 1):
        m = sum(v[2] for v in types if v[0] == q)
        a, b = incoming[q], incoming.get(q+1, 0)
        assert m == a+b
        counts.append((q, m, a))
    return dict(translations=n, profiles=types, counts=counts)


def rank(cols, prime):
    pivots = {}
    for v in cols:
        while v:
            i = min(v)
            if i not in pivots:
                pivots[i] = v
                break
            h = pivots[i]
            a = {k: (v.get(k, 0)*h[i] - h.get(k, 0)*v[i]) % prime
                 for k in h.keys() | v.keys()}
            v = {k: x for k, x in a.items() if x}
    return len(pivots)


def planar(prime):
    # Use the absolute torus-zero chains, including all three linear fields.
    # Order by Hamiltonian degree, then decreasing first exponent.
    jets = [(j-b, b) for j in range(1, 9) for b in range(j+1)]
    index = {t: i for i, t in enumerate(jets)}
    chains = []

    def search(start, w, h, v):
        if w == 4 and h == 0:
            chains.append(v)
        for i in range(start, len(jets)):
            a, b = jets[i]
            if w+a+b-2 > 4:
                break
            search(i+1, w+a+b-2, h+a-b, v+(i,))

    search(0, 0, 0, ())
    order = {v: i for i, v in enumerate(chains)}
    matrix = []
    for v in chains:
        col = Counter()
        for i, j in combinations(range(len(v)), 2):
            a, b = jets[v[i]]
            c, d = jets[v[j]]
            x = (a+c-1, b+d-1)
            if a*d == b*c or x == (0, 0):
                continue
            k = index[x]
            u = tuple(t for r, t in enumerate(v) if r not in (i, j))
            if k not in u:
                e = i+j+sum(t < k for t in u)
                col[order[tuple(sorted(u+(k,)))]] += (-1)**e * (a*d-b*c)
        matrix.append({i: z for i, z in col.items() if z})
    for v in matrix:
        twice = Counter()
        for i, x in v.items():
            for j, y in matrix[i].items():
                twice[j] += x*y
        assert not any(twice.values())
    counts = Counter(map(len, chains))
    ranks = {j: rank((a for a, v in zip(matrix, chains) if len(v) == j), prime)
             for j in counts}
    assert all(counts[j] == ranks[j] + ranks.get(j+1, 0) for j in counts)
    return [(j, counts[j], ranks[j]) for j in sorted(counts)]


if __name__ == "__main__":
    opts = argparse.ArgumentParser()
    opts.add_argument("--prime", type=int, default=104729)
    p = opts.parse_args().prime
    assert 100 < p < 10**6 and all(p % j for j in range(2, 1+int(p**0.5)))
    print(json.dumps(dict(
        prime=p, planar_columns=["degree", "chains", "boundary_rank"], planar=planar(p),
        profile_columns=["q", "b", "dimension", "F1", "X2", "F2", "X3", "F3", "X4"],
        count_columns=["q", "dimension", "incoming"],
        rows=[row(n, p) for n in (3, 4)]
    ), indent=2))
