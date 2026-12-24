"""Labelled current tests for the six-spin source at four vectors."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import sys


def append(shape, r):
    for added in combinations(range(5), r):
        value = tuple(k + (i in added) for i, k in enumerate(shape))
        if value == tuple(sorted(value, reverse=True)):
            yield value


def targets():
    cases = set()
    for s, e, b in ((4, 2, 3), (3, 2, 5), (3, 4, 3)):
        for k in range(14):
            for row in append((k, 0, 0, 0, 0), e):
                for mu in append(row, b):
                    if mu[0] <= 13:
                        cases.add((s, tuple(9 - x for x in reversed(mu))))
    assert len(cases) == 145
    return sorted(cases)


def rebuild(prime, here):
    odd = here.parents[2] / "odd"
    sys.path[:0] = [str(here / "labelled"), str(odd / "sextic"), str(odd / "quartic")]
    import algebra as a
    import replay

    a.P = prime
    import marked
    import transport
    import speed  # noqa: F401
    from pair import symmetric

    for name, size in (("forms", 4096), ("project", 2048), ("interchange", 1024), ("product", 1024)):
        f = lru_cache(size)(getattr(marked, name).__wrapped__)
        setattr(marked, name, f)
        if hasattr(transport, name):
            setattr(transport, name, f)
    cases = targets()

    class Test(transport.Labelled):
        prefix = ()

        @lru_cache(32768)
        def allowed(self, label, w):
            for n, target in cases:
                r = n - label
                if r < 0 or sum(target) - sum(w) < 2 * r or (not r and w != target):
                    continue
                if any(i > j for i, j in zip(w, target)):
                    continue
                if sum(max(0, target[i + r] - w[i]) for i in range(5 - r)) <= r:
                    return True
            return False

        def step(self, base, path=()):
            old = self.prefix
            self.prefix = path
            super().step(base, path)
            self.prefix = old

        def terms(self, base, m, label):
            if self.h == 4 and self.prefix == (1,) and label == 2 and m == 1:
                return Counter()
            return super().terms(base, m, label)

        def trim(self, base, m, label, known):
            for n, w in cases:
                assert label != n or w not in known, (self.prefix, m, w)
            return super().trim(base, m, label, known)

    base = replay.quadratic(False)
    for h in (1, 4):
        test = Test(h, (9,) * 5, 4)
        print("targets", h, len(cases))
        test.step(base)
        if h == 4:
            print("symmetric pair")
            test.step(symmetric(test, base), (1, 1))
        print("done", h)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parent = Path(sys.argv[2]) if len(sys.argv) == 3 else Path(__file__).resolve().parent
    rebuild(int(sys.argv[1]), parent)
