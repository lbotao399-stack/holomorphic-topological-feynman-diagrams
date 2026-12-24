"""Transport at determinant nine. Use --python to omit the native speedup."""

import argparse
from collections import Counter
from functools import lru_cache
from pathlib import Path
from random import Random
import sys


def shapes(n, width, rows=5):
    if not rows:
        if not n:
            yield ()
        return
    for i in range(min(n, width), -1, -1):
        if n - i <= (rows - 1) * i:
            for w in shapes(n - i, i, rows - 1):
                yield (i, *w)


def targets(h):
    if h == 3:
        yield 6, (9,) * 5
        yield 5, (9, 9, 9, 8, 8)
    elif h == 4:
        for t in range(1, 5):
            for mu in shapes(2 * t, t):
                yield 7 - t, tuple(9 - x for x in reversed(mu))
        yield 6, (9, 9, 9, 9, 8)
        yield 5, (9, 9, 8, 8, 8)
    else:
        raise ValueError(h)


def compare_hooks(a, marked, speed):
    # Compare a reproducible selection of leading tensors at the current prime.
    rng = Random(12)
    for v in [(2, 1, 0, -1, -1), (5, 4, 3, 2, 1), (6, 2, 2, 1, -2), (2, 0, 0, 0, -1)]:
        for w, pairs in a.channels(v).items():
            for _, q in pairs:
                m = rng.randint(1, 11)
                u = rng.choice(list(marked.product(w, m)))
                for i, _ in marked.forms(w, u):
                    speed.check(w, u, i, q)


def rebuild(prime, python):
    here = Path(__file__).resolve().parent
    odd = here.parents[3] / "odd"
    sys.path[:0] = [str(here), str(odd / "sextic"), str(odd / "quartic")]
    import replay
    import algebra as a

    a.P = prime
    import marked
    import transport

    if not python:
        import speed

        compare_hooks(a, marked, speed)

    # These caches affect only the time and space used during recoupling.
    for name, size in (
        ("forms", 65536),
        ("project", 16384),
        ("interchange", 8192),
        ("product", 1024),
    ):
        f = lru_cache(size)(getattr(marked, name).__wrapped__)
        setattr(marked, name, f)
        if hasattr(transport, name):
            setattr(transport, name, f)
    from pair import symmetric

    class Joint(transport.Labelled):
        def __init__(self, h):
            self.cases = tuple(targets(h))
            super().__init__(h, (9,) * 5, max(n for n, _ in self.cases))
            self.prefix = ()
            print("targets", h, len(self.cases))

        @lru_cache(32768)
        def allowed(self, label, w):
            for n, target in self.cases:
                r = n - label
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

        def step(self, base, path=()):
            old = self.prefix
            self.prefix = path
            super().step(base, path)
            self.prefix = old

        def terms(self, B, m, label):
            # The (1,1) quotient is tested separately with its transposition.
            if self.h == 4 and self.prefix == (1,) and label == 2 and m == 1:
                return Counter()
            return super().terms(B, m, label)

        def trim(self, base, m, label, known):
            # The base class checks vanishing at the final stage.
            # Check all the shorter targets here before attaching more labels.
            for n, w in self.cases:
                assert label != n or w not in known, (self.prefix, m, w)
            return super().trim(base, m, label, known)

    base = replay.quadratic(False)
    for h in (3, 4):
        test = Joint(h)
        test.step(base)
        if h == 4:
            print("symmetric pair")
            test.step(symmetric(test, base), (1, 1))
        print("done", h)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prime", type=int, choices=(1009, 1013), default=1009)
    p.add_argument("--python", action="store_true")
    args = p.parse_args()
    rebuild(args.prime, args.python)
