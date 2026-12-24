"""Current action on exceptional lattice terms and unmarked sections."""

import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

from flint import nmod_mat

here = Path(__file__).resolve().with_name("labelled")
odd = here.parents[3] / "odd"
sys.path[:0] = [str(here), str(odd / "sextic"), str(odd / "quartic")]
import algebra as a
import replay

a.P = int(sys.argv[1])
assert __debug__ and a.P in (1009, 1013)
import marked

import transport  # isort: skip
import speed
from test import compare_hooks, shapes

compare_hooks(a, marked, speed)


def targets(h, errors):
    if errors and h == 1:
        for w in ((6, 6, 0, 0, 0), (4, 4, 2, 2, 0), (4, 3, 3, 1, 1), (4, 2, 2, 2, 2)):
            yield 4, tuple(10 - x for x in reversed(w))
    if errors and h == 3:
        yield 3, (10, 10, 10, 4, 4)
    if not errors and h == 3:
        for n, s in ((9, 4), (10, 4), (12, 3)):
            for w in shapes(n, n // 2):
                yield s, tuple(10 - x for x in reversed(w))
    if not errors and h == 4:
        for w in shapes(9, 3):
            yield 4, tuple(10 - x for x in reversed(w))
        for n, s in [(8, 4), (10, 3)]:
            for w in shapes(n, n // 2):
                yield s, tuple(10 - x for x in reversed(w))


class Test(transport.Labelled):
    def __init__(self, h, errors):
        self.cases = tuple(targets(h, errors))
        self.minimum = 2 if errors else 1
        super().__init__(h, (10,) * 5, max(s for s, _ in self.cases))

    @lru_cache(65536)  # noqa: B019  # Cleared after the finite rank test.
    def allowed(self, l, w):
        for n, target in self.cases:
            r = n - l
            if r < 0 or sum(target) - sum(w) < (1 + self.minimum) * r:
                continue
            if not r and w != target:
                continue
            if any(i > j for i, j in zip(w, target)):
                continue
            if sum(max(0, target[i + r] - w[i]) for i in range(5 - r)) > r:
                continue
            return True
        return False

    def terms(self, B, m, l):
        return super().terms(B, m, l) if m >= self.minimum else Counter()

    def arrows(self, base, m, j, w, n):
        if m > self.minimum:
            return super().arrows(base, m, j, w, n)
        b, _ = super().arrows(base, 1, j, w, n)
        return b, nmod_mat(0, n, a.P)

    def trim(self, base, m, l, known):
        for n, w in self.cases:
            assert l != n or w not in known
        return super().trim(base, m, l, known)


base = replay.quadratic(False)
for h, errors in ((1, True), (3, True), (3, False), (4, False)):
    print("tests", h, "positive" if errors else "full", len(tuple(targets(h, errors))))
    Test(h, errors).step(base)
    Test.allowed.cache_clear()
    print("done", h)
