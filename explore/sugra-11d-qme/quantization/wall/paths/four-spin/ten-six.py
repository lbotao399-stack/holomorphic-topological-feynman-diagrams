"""Multi-path support of the tenth two-spinor row at five vectors."""

import sys
from collections import Counter
from contextlib import chdir
from functools import cache
from pathlib import Path
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "twelve"))
import prepare  # isort: skip  # noqa: F401

import algebra

algebra.P = int(sys.argv[1])
assert __debug__ and algebra.P in (1009, 1013)
import build
import marked
from hooks import vert

import transport as tr

tr.dual = lambda t: tuple(10 - i for i in t[::-1])
H = tr.rows()


@cache
def open_words(b, c):
    if b + c == 0:
        return {(0,) * 5}
    prev = open_words(b - 1, c) if b else open_words(0, c - 1)
    return {v for t in prev for v in vert(t, 3 if b else 5)}


@cache
def triples(v):
    return {t for u in tr.previous(v, 2) for t in tr.previous(u, 4)}


seen = set()
goals = {}
for b, c, s, r in (
    (3, 0, 2, 1),
    (3, 0, 0, 2),
    (2, 1, 3, 0),
    (2, 1, 1, 1),
    (5, 0, 1, 0),
    (4, 1, 0, 0),
):
    W = open_words(b, c)
    for j in (0, 2, 5):
        for e in sorted(set(map(sum, H[j]))):
            start = {tr.dual(t) for t in H[j] if t[0] <= 10 and sum(t) == e}
            V = start
            for k in (2,) * s + (4,) * r:
                V = {v for t in V for v in tr.previous(t, k)}
            hit = V & W
            if not hit:
                continue
            assert (j, e, b, c, s, r) == (5, 5, 3, 0, 2, 1)
            seen.update(hit)
            for t in hit:
                goals[t] = {
                    tr.dual(v)
                    for z in start
                    for v in tr.previous(z, 2)
                    if t in triples(v)
                }
    print("checked", b, c, s, r)
assert seen == {(3, 3, 1, 1, 1), (3, 3, 2, 1, 0), (3, 3, 3, 0, 0)}
tr.previous.cache_clear()
triples.cache_clear()
with TemporaryDirectory() as tmp, chdir(tmp):
    build.reconstruct()
    kk, mm = tr.modules()
    for t, W in sorted(goals.items()):
        T = Counter()
        for w in sorted(W):
            i = marked.make(w, kk[4], kk[5], mm[5])
            o = marked.make(w, kk[5], kk[6], mm[6])
            assert i.nrows() == o.ncols() and not (o * i).rank()
            ii, n, oo = i.rank(), i.nrows(), o.rank()
            assert ii == 0 and n == oo
            T.update({"i": ii, "n": n, "o": oo})
        print("target", *t, len(W), T["i"], T["n"], T["o"])
