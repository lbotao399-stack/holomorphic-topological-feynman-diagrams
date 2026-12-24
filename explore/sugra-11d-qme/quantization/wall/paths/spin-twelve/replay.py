"""Replay the determinant-twelve two-spinor kernel calculation."""

import argparse
import json
import sys
from collections import Counter, defaultdict
from contextlib import chdir, redirect_stdout
from functools import lru_cache
from io import StringIO
from itertools import combinations
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent


def setup():
    global first, second, a, marked, tr, Labelled
    sys.path.insert(0, str(here))
    from importlib import import_module

    first = import_module("first")
    a = import_module("algebra")
    marked = import_module("marked")
    second = import_module("second")

    tr = first.tr
    assert first.path == here.parent
    assert a.P == 1009
    sys.path.insert(0, str(first.path / "four-spin" / "labelled"))
    import speed

    compare_hooks = run_path(str(first.path / "four-spin" / "labelled" / "test.py"))[
        "compare_hooks"
    ]
    compare_hooks(a, marked, speed)
    Labelled = run_path(str(first.prepare.root / "odd" / "sextic" / "transport.py"))[
        "Labelled"
    ]
    for name, size in [
        ("forms", 65536),
        ("project", 8192),
        ("interchange", 4096),
        ("product", 1024),
    ]:
        fn = lru_cache(size)(getattr(marked, name).__wrapped__)
        setattr(marked, name, fn)
        if name in Labelled.step.__globals__:
            Labelled.step.__globals__[name] = fn


@lru_cache(65536)
def prev2(w):
    """Remove the current hook via the column-times-strip difference."""
    T = Counter(v for t in tr.shrink(w, 1) for v in tr.horizontalstrip(t) if t != v)
    T.subtract(v for v in tr.horizontalstrip(w) if sum(w) - sum(v) >= 2)
    assert not -T
    return set(+T)


def rows(h):
    groups = defaultdict(set)
    for collect in [first.collect, second.groups]:
        for name, m, s, r, ws in collect(h):
            print("passive", h, name, m, s, r, len(ws))
            groups[s, r].update(ws)
    return groups


def filter_rows(data, h, j, e):
    V = {tr.dual(t) for t in first.H[j] if sum(t) == e and t[0] <= 12}

    @lru_cache(None)
    def strip(s, r):
        if s + r == 0:
            return V
        if s:
            return {v for w in strip(s - 1, r) for v in prev2(w)}
        return {v for w in strip(s, r - 1) for v in tr.previous(w, 4)}

    cases = defaultdict(set)
    for (s, r), ws in sorted(data.items()):
        W = ws & strip(s, r)
        if not W:
            continue
        assert s > 0
        if j == 0:
            A = {tr.dual((s - i, s - i, i, i, 0)) for i in range(s // 2 + 1)}
            for _ in range(r):
                A = {v for w in A for v in tr.previous(w, 4)}
            assert not (W & A)
            continue
        if j in (1, 2) and not r:
            W = {w for w in W if w[0] >= 12}
        if not W:
            continue
        if r:
            assert r == 1 and j == h == e and h <= 3
            W = {u for u in strip(s, 0) if tr.previous(u, 4) & W}
        assert j == h
        cases[s].update(W)
    strip.cache_clear()
    prev2.cache_clear()
    first.clear()
    if cases:
        print("test", h, j, e, *[(s, len(v)) for s, v in sorted(cases.items())])
    return cases


def strict(h):
    data = rows(h)
    tests = {}
    for j in [h, h - 3, h - 5]:
        if j < 0:
            continue
        for e in sorted(set(map(sum, first.H[j]))):
            C = filter_rows(data, h, j, e)
            if C:
                assert j == h and (e == h or (h == 5 and e in (6, 8) and set(C) == {4}))
                tests[e] = C
    return tests


def active(h, C, base, omit=False):
    from flint import nmod_mat

    class Test(Labelled):
        def __init__(self, cases):
            super().__init__(h, (12,) * 5, max(s for s, _ in cases))
            self.cases = cases

        @lru_cache(65536)  # noqa: B019 - cleared after each finite test
        def allowed(self, l, w):
            for n, t in self.cases:
                r = n - l
                if r < 0 or sum(t) - sum(w) < 2 * r:
                    continue
                if any(x < y for x, y in zip(t, w)):
                    continue
                if not r and w != t:
                    continue
                if sum(max(0, t[i + r] - w[i]) for i in range(5 - r)) > r:
                    continue
                return True
            return False

        def arrows(self, base, m, j, w, n):
            b, c = Labelled.arrows(base, m, j, w, n)
            if omit and m == 2 and j == h:
                c = nmod_mat(0, n, a.P)
            return b, c

        def step(self, base, path=()):
            kk, _ = base
            l = len(path) + 1
            for m in range(1, max(self.target[0] + 1 - v[-1] for v in kk[h])):
                terms = self.terms(kk[h], m, l)
                if not terms:
                    continue
                assert not omit or m > 1
                S = {}
                I = O = 0
                for w, n in terms.items():
                    b, c = self.arrows(base, m, h, w, n)
                    i, r = b.rank(), c.rank()
                    I += i
                    O += r
                    if n > i + r:
                        S[w] = n - i - r
                print(
                    "step",
                    h,
                    ",".join(map(str, (*path, m))),
                    len(terms),
                    sum(terms.values()),
                    I,
                    O,
                    sum(S.values()),
                )
                if S:
                    assert all(k != l or w not in S for k, w in self.cases)
                    assert l < self.count
                    B = self.trim(base, m, l, S)
                    self.step(B, (*path, m))
                    del B
                marked.basis.cache_clear()

    T = Test(tuple(sorted((s, tr.dual(w)) for s, W in C.items() for w in W)))
    T.step(base)
    T.allowed.cache_clear()


def mask(base):
    kk, mm = base
    K = {
        v: r
        for v, r in kk[6].items()
        if not (v[1] >= 5 and v[0] + v[1] >= 11 and v[0] <= 11)
    }
    M = {q: V for q, V in mm[6].items() if q[1] in K}
    assert len(K) == 160 and len(kk[6]) == 168
    print("retain", len(K), len(kk[6]))
    return kk | {6: K}, mm | {6: M}


def exterior(fifth):
    """Build the marked degree-six terms including the width-four sources."""

    a.EXACT = False
    a.EXTERIOR = True
    a.channels.cache_clear()
    a.rel = {}
    a.K2 = Counter(a.weight(x, y) for x, y in combinations(a.qwt, 2))
    one = (2, 0, 0, 0, -1)
    old = {a.zero: 1}
    cur = {one: 1}
    maps = {(a.zero, one, 0): [[1]]}
    for j in range(2, 7):
        want = None if j < 6 else {w for w in fifth if sum(w) == 6}
        new, maps = a.build(j, old, cur, maps, want, width=18)
        Path(f"E{j}.json").write_text(
            json.dumps([[v, w, i, c] for (v, w, i), c in maps.items()])
        )
        print("exterior", j, len(new), sum(new.values()), len(maps))
        old, cur = cur, new
    a.EXTERIOR = False
    a.K2.subtract(Counter(a.wt(q) for q in a.cs))
    a.channels.cache_clear()
    a.rel = a.relations()


def marked_product(w, j, kk, mm):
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
        assert w[0] >= 4
        a, b, c = (marked_product(w, j, kk, mm) for j in (3, 4, 5))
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


def late(tests):
    from cup import join
    from secondary import multiply, prec

    @lru_cache(65536)
    def reaches(w, n, W):
        if n == 0:
            return w in W
        return any(reaches(v, n - 1, W) for v in prev2(w))

    T = {}
    for e in (6, 8):
        W = tuple(sorted(tests[e][4]))
        T[e] = {}
        for w in first.H[5]:
            if w[0] > 12 or sum(w) != e:
                continue
            U = {tr.dual(v) for v in prev2(tr.dual(w)) if reaches(v, 3, W)}
            if U:
                T[e][w] = U
        reaches.cache_clear()
        prev2.cache_clear()
        first.clear()
    prior = a.passive(first.path / "four-spin" / "fifth.log")
    fifth = {w: prior.get(w, 1) for edges in T.values() for w in edges}
    exterior(fifth)
    kk, mm = tr.modules()
    G = dict(classes(fifth, kk, mm))
    outputs = set()
    for e, edges in T.items():
        U = set.union(*edges.values())
        B = {k: G[k].ncols() for k in edges}
        tests = {
            w
            for v in B
            for w in a.channels(v)
            if any(
                marked.product(w, sum(u) - sum(w) - 1).get(u, 0)
                for u in U
                if sum(u) > sum(w) + 1
            )
        }
        C = {}
        maps = {}
        for w in sorted(tests):
            a1, b = (marked_product(w, j, kk, mm) for j in (4, 5))
            if b.ncols() != a1.rank() + b.rank():
                print("omit", e, *w)
                continue
            if not b.nrows():
                continue
            jobs = {
                (v, w, i): multiply(v, w, i) * G[v]
                for v in B
                for i in range(len(a.channels(v).get(w, ())))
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
        outputs.update(C)
        print("maps", e, len(B), len(tests), len(C), len(maps))
        N = O = 0
        for j, w in enumerate(sorted(U, key=lambda x: (sum(x), x))):
            M = marked.make(w, B, C, maps)
            n = M.ncols()
            r = M.rank()
            assert n == r
            N += n
            O += r
            if j % 100 == 99:
                marked.basis.cache_clear()
                marked.forms.cache_clear()
        print("late", e, len(U), N, O)
    return outputs


def outgoing(retained, extra):
    # The test rows used at six, including a positive linear generator.
    for name, W in [
        ("later", extra | first.H[3] | first.H[1]),
        ("quadratic", set(retained[0][6])),
    ]:
        assert all(
            v[0] > 11 or (sum(v[:3]) <= 13 and (v[1] < 5 or v[0] + v[1] < 11))
            for v in W
        )
        first.H[6] = W
        first.clear()
        first.witness.clear()
        data = rows(6)
        print("out", name, len(W), len(data))
        for w in sorted(first.witness):
            print("witness", *w)
        if name == "later":
            assert not data
        else:
            assert data.keys() == {(3, 0)}
            assert data[3, 0] == {(5, 4, 3, 2, 2), (5, 5, 2, 2, 1), (5, 5, 2, 2, 2)}


def rebuild():
    setup()
    import build

    with TemporaryDirectory() as tmp, chdir(tmp):
        build.reconstruct()
        base = tr.modules()
        second.third()
        for h in range(5, -1, -1):
            tests = strict(h)
            if not h:
                assert not tests
                continue
            if h < 5:
                active(h, tests[h], base)
                continue
            reduced = mask(base)
            extra = late(tests)
            outgoing(reduced, extra)
            active(h, {s: v for s, v in tests[h].items() if s != 4}, reduced)
            active(h, {4: tests[h][4]}, reduced, True)


def check(log):
    T = Counter()
    for line in log.splitlines():
        p = line.split()
        if p[0] == "step":
            h = int(p[1])
            middle, inc, out, rest = map(int, p[4:])
            assert middle == inc + out + rest
            assert not rest or "," not in p[2]
            T[h] += middle
        if p[0] == "late":
            assert p[-2] == p[-1]
            T[5] += int(p[-1])
        if p[0] == "third":
            assert p[-1] == "0"
    assert set(T) == set(range(1, 6))
    print("Current multiplicities", sorted(T.items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--check", action="store_true", help="Check the recorded arithmetic only"
    )
    args = parser.parse_args()
    sys.argv = sys.argv[:1]
    saved = (here / "replay.log").read_text()
    if not args.check:
        buf = StringIO()
        with redirect_stdout(buf):
            rebuild()
        assert buf.getvalue() == saved
    check(saved)
