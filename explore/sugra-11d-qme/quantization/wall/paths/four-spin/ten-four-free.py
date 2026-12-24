"""Three-triple injection and the injective fifth transport restriction."""

import sys
from collections import Counter, defaultdict
from contextlib import chdir
from itertools import combinations
from math import comb
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

from flint import fmpz_mat

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root.parent / "twelve"))
import prepare  # isort: skip  # noqa: F401

import algebra

algebra.P = int(sys.argv[1])
assert __debug__ and algebra.P in (1009, 1013)
import build
import marked

import transport as tr


def top():
    # Each of the three identical species squares is tested by (1,r)^2.
    # Store the coefficient of r^i t^j on the four columns.
    poly = Counter()
    for k in range(7):
        poly[k, k] += comb(6, k) * ((-1) ** k - 1)
        poly[k, 6 - k] += comb(6, k) * (1 - (-1) ** k)
    poly = {a: b for a, b in sorted(poly.items()) if b}
    assert poly == {(1, 1): -12, (1, 5): 12, (5, 1): 12, (5, 5): -12}
    print("species polynomial", poly)

    # Highest weights of the third exterior power of the exterior triples.
    triples = list(combinations(range(5), 3))
    words = list(combinations(triples, 3))
    W = defaultdict(list)
    for word in words:
        w = tuple(sum(i in t for t in word) for i in range(5))
        W[w].append(word)
    assert len(words) == 120
    out = {}
    for w, cols in sorted(W.items()):
        if list(w) != sorted(w, reverse=True):
            continue
        rows = {}
        for j, word in enumerate(cols):
            for k, t in enumerate(word):
                for i in range(4):
                    if i + 1 not in t or i in t:
                        continue
                    u = list(word)
                    u[k] = tuple(i if d == i + 1 else d for d in t)
                    if len(set(u)) < 3:
                        continue
                    sign = (-1) ** sum(x > y for x, y in combinations(u, 2))
                    key = (i, tuple(sorted(u)))
                    rows.setdefault(key, [0] * len(cols))[j] += sign
        rank = fmpz_mat(list(rows.values())).rank() if rows else 0
        if len(cols) > rank:
            out[w] = len(cols) - rank
    assert out == {(3, 2, 2, 2, 0): 1, (3, 3, 1, 1, 1): 1}
    print("triples", len(words), out)


top()
# Repeat the actual ambient test. The outgoing rank alone is needed.
grade = run_path(str(root / "ten-grade.py"))
tests = grade["candidates"]()
key = (5, 10, 3, 0)
W = tests[key]
print("local open types", sorted(W))
goals = {tr.dual(v) for w in W for v in grade["late"](w, (2, 2), 5)}
tr.previous.cache_clear()
with TemporaryDirectory() as tmp, chdir(tmp):
    build.reconstruct()
    kk, mm = tr.modules()
    totals = Counter()
    for w in sorted(goals):
        m = sum(w) - 6
        if m < 1:
            continue
        dim = sum(k * marked.product(t, m).get(w, 0) for t, k in kk[5].items())
        if not dim:
            continue
        c = marked.make(w, kk[5], kk[6], mm[6])
        assert c.ncols() == dim == c.rank()
        totals[m] += dim
    print("outgoing ranks by m", sorted(totals.items()))
    print("outgoing total", sum(totals.values()))
    assert sum(totals.values()) == 432
