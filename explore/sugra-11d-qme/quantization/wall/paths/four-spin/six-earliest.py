"""The two lowest odd rows of the six-spinor free transport calculation."""

import sys
from contextlib import chdir
from functools import cache, lru_cache
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "twelve"))
import prepare  # isort: skip

import algebra

algebra.P = int(sys.argv[1])
assert __debug__ and algebra.P in (1009, 1013)
import build
import marked
from hooks import vert

import transport as tr

sys.path.insert(0, str(root / "labelled"))
if "--python" not in sys.argv:
    import speed
    from test import compare_hooks

    compare_hooks(algebra, marked, speed)
Labelled = run_path(str(prepare.root / "odd" / "sextic" / "transport.py"))["Labelled"]

tr.dual = lambda w: tuple(9 - i for i in w[::-1])
H = tr.rows()


@cache
def passive(h, s, r):
    if r + s == 0:
        return {tr.dual(w) for w in H[h] if tr.dual(w)[4] >= 0}
    return {
        u
        for v in (passive(h, s - 1, r) if s else passive(h, 0, r - 1))
        for u in tr.previous(v, 2 if s else 4)
    }


def cases(h, j):
    for k in (1, 3, 5, 0):
        n = k or 5
        for r in range((16 - h - n) // 4 + 1):
            s = (16 - h - n - 4 * r) // 2
            U = passive(j, s, r)
            V = (
                {(1,) * k + (0,) * (5 - k)}
                if k
                else {
                    v
                    for t in range(10 + j)
                    for w in vert((t, 0, 0, 0, 0), 2)
                    for v in vert(w, 3)
                }
            )
            W = U & V
            if W:
                yield k, s, r, W


@cache
def C4(w, r):
    if not r:
        return {w}
    return {v for u in tr.previous(w, 4) for v in C4(u, r - 1)}


def goals(h, j):
    out = set()
    for k, s, r, W in cases(h, j):
        for u in passive(j, s, 0):
            if W & C4(u, r):
                assert s
                out.add((s, tr.dual(u)))
    return sorted(out)


class Test(Labelled):
    def __init__(self, h, cases):
        self.cases = tuple(cases)
        super().__init__(h, (9,) * 5, max(s for s, _ in self.cases))

    def allowed(self, l, w):
        return within(self.cases, l, w)

    def trim(self, base, m, l, known):
        for n, w in self.cases:
            assert l != n or w not in known, (l, m, w)
        return super().trim(base, m, l, known)


@lru_cache(65536)
def within(cases, l, w):
    for n, target in cases:
        r = n - l
        if r < 0 or sum(target) - sum(w) < 2 * r:
            continue
        if not r and w != target:
            continue
        if any(i > j for i, j in zip(w, target)):
            continue
        if sum(max(0, target[i + r] - w[i]) for i in range(5 - r)) > r:
            continue
        return True
    return False


with TemporaryDirectory() as tmp, chdir(tmp):
    build.reconstruct()
    base = tr.modules()
    for h, j, expected in ((1, 1, 436), (3, 3, 308), (3, 0, 42)):
        for k, s, r, W in cases(h, j):
            print("marks", h, j, k, s, r, len(W))
        G = goals(h, j)
        print("targets", h, j, len(G))
        assert len(G) == expected
        Test(j, G).step(base)
        print("done", h, j)
