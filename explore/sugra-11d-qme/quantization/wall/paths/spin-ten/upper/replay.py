"""Degree-25 spinor-kernel comparison at six to nine vector arguments."""

import argparse
import json
import runpy
import sys
import tempfile
from collections import Counter
from contextlib import chdir, redirect_stdout
from io import StringIO
from itertools import combinations
from pathlib import Path

here = Path(__file__).resolve().parent


def algebra_run(mode, fifth):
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
            want = {w for v in cur for w in a.channels(v) if w[1] >= 5}
            assert max(w[0] for w in want) <= 9
        if a.EXTERIOR and j == 6:
            want = {w for w in fifth if sum(w) == 6 and w[0] >= 5}
        new, maps = a.build(j, old, cur, maps, want, width=18)
        if a.EXACT:
            ref = load_maps(j)
            assert new == K(j) and set(maps) == set(ref)
            for k, m in maps.items():
                assert [[a.mod(x) for x in v] for v in m] == ref[k]
        else:
            Path(f"{mode}{j}.json").write_text(
                json.dumps([[v, w, i, c] for (v, w, i), c in maps.items()])
            )
        print(mode, j, len(new), sum(new.values()), len(maps))
        old, cur = cur, new
    a.channels.cache_clear()


def candidates(j, types):
    from active import productL

    weights = Counter()
    for v, r in types.items():
        for m in range(2, 20 - j - v[-1]):
            for w, k in productL(v, m).items():
                if w[0] > 18 - j or sum(w) <= j:
                    continue
                if j <= 5 and w[0] <= 9:
                    continue
                if j >= 6 and w[j - 5] < 5:
                    continue
                weights[w] += k * r
    return weights


def primary():
    from active import K, load_maps, make
    from algebra import zero

    kk = {j: K(j) for j in range(2, 8)}
    mm = {j: load_maps(j) for j in range(2, 8)}
    one = (2, 0, 0, 0, -1)
    kk[0] = {zero: 1}
    kk[1] = {one: 1}
    mm[1] = {(zero, one, 0): [[1]]}
    allrows = {}
    for j in range(2, 8):
        kept = {}
        terms = candidates(j, kk[j - 1])
        ins = outs = 0
        for w, n in sorted(terms.items()):
            b = make(w, j - 1, kk[j - 2], kk[j - 1], mm[j - 1])
            c = make(w, j, kk[j - 1], kk[j], mm[j])
            assert b.nrows() == c.ncols() == n
            assert not (c * b).rank()
            i, r = b.rank(), c.rank()
            assert n >= i + r
            ins += i
            outs += r
            if n != i + r:
                assert j == 5
                kept[w] = n - i - r
        print(
            "primary",
            j,
            len(terms),
            max(terms.values()),
            sum(terms.values()),
            ins,
            outs,
            sum(kept.values()),
        )
        for w, r in kept.items():
            print("upper", *w, r)
        allrows[j] = kept
    return allrows[5]


def marked(w, j, kk, mm):
    from active import make

    return make(w, j, kk[j - 1], kk[j], mm[j])


def classes(fifth, kk, mm):
    from algebra import P
    from cup import descend, join, lift, matrices
    from flint import nmod_mat
    from secondary import choose, inds

    E = {j: matrices(f"E{j}.json") for j in range(2, 7)}
    pi = {(2, 0, 0, 0, -1): nmod_mat([[1]], P)}
    for j in range(2, 5):
        pi = descend(E[j], matrices(f"K{j}.json"), pi)
    for w, n in sorted(fifth.items()):
        if w[0] < 5:
            continue
        a, b, c = (marked(w, j, kk, mm) for j in (3, 4, 5))
        assert a.rank() + b.rank() == b.ncols()
        assert not (c * b).rank() and c.ncols() - c.rank() - b.rank() == n
        if sum(w) == 6:
            W, dims = lift(w, E[4], E[5], E[6], pi)
            assert dims[0] - dims[2] == kk[6].get(w, 0)
            assert not (c * W).rank()
        else:
            Z, d = c.nullspace()
            W = choose(Z, list(range(d)))
        ii = [i - b.ncols() for i in inds(join([b, W])) if i >= b.ncols()]
        assert len(ii) == n
        yield w, choose(W, ii)


def second(fifth):
    from active import K, load_maps, make, productL, project
    from algebra import channels
    from cup import join, offsets
    from secondary import multiply, prec

    kk = {j: K(j) for j in range(2, 7)}
    mm = {j: load_maps(j) for j in range(2, 7)}
    H = dict(classes(fifth, kk, mm))
    marked_line = (11, -1, -1, -1, -2)
    output = (11, 1, -1, -1, -3)
    assert len(channels(marked_line)[output]) == 1
    for s in sorted({sum(v) for v in H}):
        B = {v: c.ncols() for v, c in H.items() if sum(v) == s}
        U = candidates(6, B)
        tests = {
            w
            for v in B
            for w in channels(v)
            if 5 <= w[0] <= 13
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
            assert s == 6 and r + 1 == n and w[2:] == (-1, -1, -1)
            start, d = offsets(B, w)
            k = start[marked_line, 0]
            assert d == n and all(A[i, k] == 0 for i in range(A.nrows()))
            coeff = [
                c for u, v, a, b, c in project(marked_line, w) if u == 0 and v == output
            ]
            assert coeff and all(coeff)
            print("detected", *w, *coeff)
            extra += 1
        print("secondary", s, len(B), len(U), sum(U.values()), tested, extra)


def support(paths):
    first = runpy.run_path(str(paths / "spin-ten" / "first.py"))
    for h in range(6, 10):
        for f in (1, 3, 5):
            for (s, r), ws in sorted(first["supports"](f, h).items()):
                assert not r and s <= 1
                for w in ws:
                    for v in first["pieri"](w, (1,) * s):
                        # Appending one unrestricted horizontal strip interlaces.
                        lam = tuple(10 - i for i in reversed(v))
                        assert lam[0] <= min(10, 18 - h)
                        if h == 6:
                            assert lam[1 + s] >= 5 and sum(lam[s:]) >= 13
                        elif h == 7:
                            assert lam[2 + s] >= 5 or not s and lam[4] >= 4
                        else:
                            assert not s and lam[h - 5] >= 5
                print("first", h, f, s, len(ws))
    for v in first["pieri"]((1,) * 5, (3,) * 4):
        assert v[0] <= 5 and v[4] >= 1 and sum(10 - i for i in v[:4]) >= 13


def rebuild(root):
    paths = root / "wall" / "paths"
    sys.path[:0] = [str(here), str(root / "odd" / "quartic")]
    from algebra import passive

    from high import direct

    support(paths)
    fifth = passive(paths / "four-spin" / "fifth.log")
    direct(paths)
    algebra_run("K", fifth)
    algebra_run("Q", fifth)
    import algebra as a

    a.EXACT = False
    a.rel = a.relations()
    top = primary()
    for w in [(12, -1, -1, -1, -2), (13, -1, -1, -1, -2)]:
        assert top.pop(w) == 1
    fifth.update(top)
    algebra_run("E", fifth)
    a.EXTERIOR = False
    a.K2.subtract(Counter(a.wt(q) for q in a.cs))
    a.rel = a.relations()
    second(fifth)


def check(records):
    primary = {}
    secondary = {}
    for line in records.splitlines():
        t = line.split()
        if t[0] == "primary":
            j, _, _, n, r, s, d = map(int, t[1:])
            assert n == r + s + d and d == (8 if j == 5 else 0)
            primary[j] = n
        if t[0] == "secondary":
            j, _, _, n, r, s = map(int, t[1:])
            assert n == r + s and s == (18 if j == 6 else 0)
            secondary[j] = n
    assert set(primary) == set(range(2, 8))
    assert set(secondary) == {6, 8, 9, 10, 11}
    print("Quadratic rows", sum(primary.values()))
    print("Higher rows", sum(secondary.values()))
    print("Six- and seven-vector tests exhausted")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check",
        action="store_true",
        help="Check arithmetic without rebuilding matrices",
    )
    args = parser.parse_args()
    saved = (here / "upper.log").read_text()
    if not args.check:
        output = StringIO()
        with tempfile.TemporaryDirectory() as tmp, chdir(tmp), redirect_stdout(output):
            rebuild(here.parents[3])
        assert output.getvalue() == saved
    check(saved)
