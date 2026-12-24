"""Seven-vector passive test for the high third and fifth rows through width twelve."""

import json
import sys
from collections import Counter
from contextlib import chdir
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

assert __debug__
last = "--twelve" in sys.argv
if last:
    sys.argv.remove("--twelve")
wide = "--ten" in sys.argv
assert not (last and wide)
shift = 3 if last else int(wide)
if wide:
    sys.argv.remove("--ten")
root = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) == 2
    else Path(__file__).resolve().parents[3]
)
paths = root / "wall" / "paths"
sys.path[:0] = [str(paths / "spin-ten" / "upper"), str(root / "odd" / "quartic")]


def wanted(j, w):
    if sum(w) <= j:
        return False
    if last:
        if j == 6:
            return (w[0] in (12, 13) and w[1] == 4) or (w[0] == 13 and w[1] >= 5)
        assert j == 7
        return (w[0] in (11, 12) and w[1] >= 6 and w[2] == 4) or (
            w[0] == 12 and w[2] >= 5
        )
    if j == 6:
        return (w[0] == 11 if wide else 6 <= w[0] <= 10) and w[1] == 4
    assert j == 7
    return (w[0] == 10 if wide else w[0] <= 9) and w[1] >= 6 and w[2] == 4


def candidates(j, types):
    from active import productL

    weights = Counter()
    for v, n in types.items():
        for m in range(2, 13 + shift - v[-1]):
            for w, k in productL(v, m).items():
                if wanted(j, w):
                    weights[w] += n * k
    return weights


def products(mode, fifth, fourth=False):
    import algebra as a
    from active import K, load_maps

    a.EXACT = mode == "Q"
    a.EXTERIOR = mode == "E"
    a.channels.cache_clear()
    a.rel = {} if a.EXTERIOR else a.relations()
    a.K2 = Counter(a.weight(x, y) for x, y in combinations(a.qwt, 2))
    if not a.EXTERIOR:
        a.K2.subtract(Counter(a.wt(q) for q in a.cs))
    one = (2, 0, 0, 0, -1)
    old = {a.zero: 1}
    cur = {one: 1}
    maps = {(a.zero, one, 0): [[1]]}
    for j in range(2, 7 if a.EXTERIOR else 8):
        want = None
        if j == 7:
            want = {
                w
                for v in cur
                for w in a.channels(v)
                if (w[2] >= 3 if fourth else w[0] >= (5 if last else 6) and w[1] >= 4)
            }
        if a.EXTERIOR and j == 6:
            want = {w for w in fifth if sum(w) == 6 and w[0] >= 4}
        new, maps = a.build(j, old, cur, maps, want, width=18)
        if a.EXACT:
            ref = load_maps(j)
            assert new == K(j) and set(maps) == set(ref)
            for k, t in maps.items():
                assert [[a.mod(x) for x in row] for row in t] == ref[k]
        else:
            Path(f"{mode}{j}.json").write_text(
                json.dumps([[v, w, i, c] for (v, w, i), c in maps.items()])
            )
        print(mode, j, len(new), sum(new.values()), len(maps), flush=True)
        old, cur = cur, new
    a.channels.cache_clear()


def classes(fifth, kk, mm):
    from algebra import P
    from cup import descend, join, lift, matrices
    from flint import nmod_mat
    from replay import marked
    from secondary import choose, inds

    E = {j: matrices(f"E{j}.json") for j in range(2, 7)}
    pi = {(2, 0, 0, 0, -1): nmod_mat([[1]], P)}
    for j in range(2, 5):
        pi = descend(E[j], matrices(f"K{j}.json"), pi)
    for w, n in sorted(fifth.items()):
        if w[0] < 4 or w[0] > 11 + shift:
            continue
        a, b, c = (marked(w, j, kk, mm) for j in (3, 4, 5))
        assert a.rank() + b.rank() == b.ncols()
        assert not (c * b).rank() and c.ncols() - c.rank() - b.rank() == n
        if sum(w) == 6:
            W, dims = lift(w, E[4], E[5], E[6], pi)
            assert dims[0] - dims[2] == kk[6].get(w, 0)
            assert not (c * W).rank()
        else:
            z, d = c.nullspace()
            W = choose(z, list(range(d)))
        ii = [i - b.ncols() for i in inds(join([b, W])) if i >= b.ncols()]
        assert len(ii) == n
        yield w, choose(W, ii)


def second(fifth, kk, mm):
    from active import make, productL, project
    from algebra import channels
    from cup import join, offsets
    from replay import marked
    from secondary import multiply, prec

    H = dict(classes(fifth, kk, mm))
    pivot = (11, -1, -1, -1, -2)
    output = (11, 1, -1, -1, -3)
    assert len(channels(pivot)[output]) == 1
    for s in sorted({sum(v) for v in H}):
        B = {v: c.ncols() for v, c in H.items() if sum(v) == s}
        U = candidates(6, B)
        tests = {
            w
            for v in B
            for w in channels(v)
            if 4 <= w[0] <= 11 + shift
            and any(sum(u) > s + 1 and u in productL(w, sum(u) - s) for u in U)
        }
        C = {}
        maps = {}
        for w in sorted(tests):
            a, b = (marked(w, j, kk, mm) for j in (4, 5))
            if b.ncols() != a.rank() + b.rank():
                print("omit", s, *w)
                continue
            if not b.nrows():
                continue
            jobs = {
                (v, w, i): multiply(v, w, i) * H[v]
                for v in B
                for i in range(len(channels(v).get(w, ())))
            }
            if not jobs:
                continue
            z = join([b, *jobs.values()])
            r0 = b.rank()
            R, r = z.rref()
            if r == r0:
                continue
            C[w] = r - r0
            j = b.ncols()
            for key, Y in jobs.items():
                maps[key] = [
                    [int(R[i, k]) for k in range(j, j + Y.ncols())]
                    for i in range(r0, r)
                ]
                j += Y.ncols()
            prec.cache_clear()
        tested = extra = 0
        for w, n in sorted(U.items()):
            A = make(w, 6, B, C, maps)
            assert A.ncols() == n
            r = A.rank()
            tested += r
            if r == n:
                continue
            assert s == 6 and r + 1 == n
            if last:
                assert w[2:] == (-1, -1, -1) and w[1] <= 10
            else:
                assert w == (10 + wide, 4, -1, -1, -1)
            start, d = offsets(B, w)
            k = start[pivot, 0]
            assert d == n and all(A[i, k] == 0 for i in range(A.nrows()))
            coeff = [c for u, v, a, b, c in project(pivot, w) if u == 0 and v == output]
            assert any(coeff)
            if not last:
                assert coeff == ([809, 897] if wide else [10])
            print("detected", *w, *coeff)
            extra += 1
        print(
            "secondary", s, len(B), len(U), sum(U.values()), tested, extra, flush=True
        )


def run():
    import algebra as a
    from active import K, load_maps
    from high import direct
    from replay import marked

    del sys.argv[1:]
    direct(paths)
    if last:
        import runpy

        from high import ce, rank, root, vectors

        pr = runpy.run_path(str(paths / "four-spin" / "passive.py"))["pr"]
        w = (14, -1, -1, -1, -2)
        V = vectors(4, 14)
        assert all(not root(z, i, i + 1) for z in V for i in range(4))
        D = [ce(z) for z in V]
        assert all(not ce(z) for z in D)
        assert len(V) == pr.size(w, pr.shifts(5), 5) == rank(D) == 7
        print("direct", *w, len(V), rank(D), flush=True)
    fifth = a.passive(paths / "four-spin" / "fifth.log")
    for w in [
        (10, 1, -1, -1, -3),
        (10, 1, -1, -1, -1),
        (11, -1, -1, -1, -2),
        (11, 1, -1, -1, -1),
    ]:
        fifth[w] = 1
    for m in range(12, 12 + shift):
        fifth[m, 1, -1, -1, -1] = 1
    for mode in ("K", "Q", "E"):
        products(mode, fifth)
    a.EXTERIOR = False
    a.K2.subtract(Counter(a.wt(q) for q in a.cs))
    a.rel = a.relations()
    kk = {j: K(j) for j in range(2, 8)}
    mm = {j: load_maps(j) for j in range(2, 8)}
    if last:
        from active import productL

        X = {
            w
            for v in kk[5]
            for m in range(3, 15 - v[-1])
            for w in productL(v, m)
            if w[0] == 13 and w[3] >= 3
        }
        assert not any(w[3] >= 3 for w in kk[6])
        r = 0
        for w in sorted(X):
            b, c = (marked(w, j, kk, mm) for j in (5, 6))
            assert b.ncols() == 0 and c.rank() == c.ncols() and c.ncols() == b.nrows()
            r += c.rank()
        print("fourth", len(X), r, flush=True)
    second(fifth, kk, mm)
    for j in (7, 6):
        U = candidates(j, kk[j - 1])
        inside = outside = 0
        for w, n in sorted(U.items()):
            b = marked(w, j - 1, kk, mm)
            c = marked(w, j, kk, mm)
            assert b.nrows() == c.ncols() == n
            assert not (c * b).rank()
            r, t = b.rank(), c.rank()
            assert n == r + t, (j, w, n, r, t)
            inside += r
            outside += t
        print("primary", j, len(U), sum(U.values()), inside, outside, flush=True)


if __name__ == "__main__":
    with TemporaryDirectory() as tmp, chdir(tmp):
        run()
