"""The two lowest odd rows of the tenth two-spinor transport calculation."""

import sys
from collections import Counter
from functools import cache, lru_cache
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "twelve"))
import prepare  # isort: skip

import algebra

algebra.P = int(sys.argv[1])
assert __debug__ and algebra.P in (1009, 1013)
import marked
from active import make, productL
from hooks import vert

import transport as tr

sys.path.insert(0, str(root / "labelled"))
if "--python" not in sys.argv:
    import speed
    from test import compare_hooks

    compare_hooks(algebra, marked, speed)
sys.modules.pop("transport")
sys.path.insert(0, str(prepare.root / "odd" / "sextic"))
from pair import quotient

from transport import Labelled


def dual(w):
    return tuple(10 - i for i in w[::-1])


H = tr.rows()


@cache
def passive(h, s, r):
    if r + s == 0:
        return {dual(w) for w in H[h] if dual(w)[4] >= 0}
    return {
        u
        for v in (passive(h, s - 1, r) if s else passive(h, 0, r - 1))
        for u in tr.previous(v, 2 if s else 4)
    }


@cache
def exterior(b, c):
    if not b + c:
        return {(0,) * 5}
    prev = exterior(b - 1, c) if b else exterior(0, c - 1)
    return {v for t in prev for v in vert(t, 3 if b else 5)}


def cases():
    # Only the unshifted h=3 test can require quadratic matrices.
    for c in (0, 1):
        for b in range(1 - c, 7, 2):
            n = 19 - 3 * b - 5 * c
            for r in range(n // 4 + 1):
                s = (n - 4 * r) // 2
                if s == 8:
                    # The E2 equation treats this one in the coupled complex.
                    assert (b, c, r) == (1, 0, 0)
                    continue
                if b + c > 1 or c:
                    yield s, r, exterior(b, c), 0
                else:
                    for p in (2, 3) if r else (2,):
                        yield s, r, {(1,) * p + (0,) * (5 - p)}, p


@cache
def C4(w, r):
    if not r:
        return {w}
    return {v for u in tr.previous(w, 4) for v in C4(u, r - 1)}


def goals():
    out = set()
    for s, r, W, p in cases():
        if not s:
            if p:
                assert r == 4 and p in (2, 3)
            else:
                assert all(not W & C4(u, r) for u in passive(3, 0, 0)), (s, r, W)
            continue
        for u in passive(3, s, 0):
            if W & C4(u, r):
                out.add((s, dual(u)))
    return sorted(out)


def fourth(base, p):
    kk, mm = base
    W = Counter()
    form = (1,) * p + (0,) * (5 - p)
    for t, n in kk[3].items():
        for m in range(11 - t[-1]):
            for w, k in productL(t, m).items():
                u = tuple(9 - x for x in w[::-1])
                if u[-1] >= 0 and form in C4(u, 3):
                    assert m >= 3
                    W[w] += n * k
    incoming = middle = outgoing = 0
    for w, n in W.items():
        b = make(w, 3, kk[2], kk[3], mm[3])
        c = make(w, 4, kk[3], kk[4], mm[4])
        assert n == c.ncols() == b.nrows() and not (c * b).rank()
        i, r = b.rank(), c.rank()
        assert i + r == n
        incoming += i
        middle += n
        outgoing += r
    print("fourth", p, len(W), incoming, middle, outgoing)


for name, size in (
    ("forms", 65536),
    ("project", 8192),
    ("interchange", 4096),
    ("product", 1024),
):
    fn = lru_cache(size)(getattr(marked, name).__wrapped__)
    setattr(marked, name, fn)
    if name in Labelled.step.__globals__:
        Labelled.step.__globals__[name] = fn


class Test(Labelled):
    def __init__(self, h, cases):
        self.cases = tuple(cases)
        self.block = 0
        self.new_label = 0
        super().__init__(h, (10,) * 5, max(s for s, _ in self.cases))

    def terms(self, B, m, l):
        # The first cohomology of the kernel is zero at constant
        # next momentum. Keep the whole outgoing arrow at m=2.
        if l == self.block and m == 1:
            return {}
        return super().terms(B, m, self.new_label or l)

    @lru_cache(65536)  # noqa: B019  # Cleared after the finite rank test.
    def allowed(self, l, w):
        for n, target in self.cases:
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

    def trim(self, base, m, l, known):
        for n, w in self.cases:
            assert l != n or w not in known, (l, m, w)
        return super().trim(base, m, l, known)


quadratic = run_path(str(prepare.root / "odd" / "sextic" / "replay.py"))["quadratic"]
base = quadratic(False)
quadratic(True, base)
algebra.EXACT = False
algebra.channels.cache_clear()
algebra.rel = algebra.relations()
for p in (2, 3):
    fourth(base, p)
G = goals()
print("targets", len(G), *(sum(n == s for n, _ in G) for s in range(1, 9)))
obj = Test(3, [(s, w) for s, w in G if s <= 4])
print("labelled")
obj.step(base)
obj.allowed.cache_clear()
obj = Test(3, [(s, w) for s, w in G if s >= 5])
curr = base
prev = None
symbols = None
for i in range(3):
    obj.block = i + 1 if i < 2 else 0
    print("kernel-prefix" if obj.block else "symmetric", i)
    obj.step(curr, (1,) * i)
    if i == 2:
        break
    obj.block = 0
    obj.new_label = i + 1
    new, ns = quotient(obj, curr, prev, symbols)
    obj.new_label = 0
    prev, curr, symbols = curr[0], new, ns
obj.allowed.cache_clear()
print("done")
