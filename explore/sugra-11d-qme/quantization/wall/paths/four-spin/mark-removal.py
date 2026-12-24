"""All fourth-trace rows in the free bracket quotient. Use python-flint."""

import argparse
import sys
from functools import cache, lru_cache
from itertools import combinations, pairwise, product
from pathlib import Path


def cases():
    # vector degree, D labels, passive closed forms, undifferentiated rank.
    # A negative rank -t requests every partition of 2t of width at most t.
    for r in range(2, 5):
        s = 8 - 2 * r
        yield 4, s, (4,) * (r - 1), 2
        for c in [2] if r == 2 else [0, 1, 2]:
            slots = (3,) * c + (4,) * (r - c)
            h = 4
            while slots and h >= 0:
                j, slots = slots[0], slots[1:]
                for p in reversed(range(j)):
                    if h >= 0:
                        yield h, s, slots, p
                    h -= 1
            assert h < 0
    yield 4, 3, (4,), 4
    yield 4, 3, (3,), 5
    for r in range(1, 4):
        for t in range(1, min(4, 7 - 2 * r) + 1):
            yield 4, 7 - 2 * r - t, (4,) * r, -t


def complement(w):
    return tuple(9 - x for x in reversed(w))


def ordered(w):
    return all(x >= y for x, y in pairwise(w))


@cache
def passive(h, slots, p):
    if p >= 0:
        keep = {(1,) * p + (0,) * (5 - p)}
    else:
        keep = {
            w
            for w in product(range(1 - p), repeat=5)
            if sum(w) == -2 * p and ordered(w)
        }
    for j in slots:
        # A closed j-form lies in a potential column times a nonempty strip.
        more = set()
        for w in keep:
            for ix in combinations(range(5), j - 1):
                v = tuple(x + (i in ix) for i, x in enumerate(w))
                if not ordered(v):
                    continue
                for z in product(
                    range(v[0], 10 + h), *(range(b, a + 1) for a, b in pairwise(v))
                ):
                    if z != v:
                        more.add(z)
        keep = more
    return keep


@cache
def drop(w):
    # Remove one potential box, then a nonempty horizontal strip.
    out = set()
    for i in range(5):
        v = tuple(x - (j == i) for j, x in enumerate(w))
        if min(v) >= 0 and ordered(v):
            out.update(
                t
                for t in product(*(range(b, a + 1) for a, b in zip(v, v[1:] + (0,))))
                if t != v
            )
    return out


def targets(h, heights):
    rows = [{complement(w) for w in heights[h]}]
    for _ in range(4):
        rows.append({v for w in rows[-1] for v in drop(w)})
    tests = set()
    for degree, s, slots, p in sorted(set(cases())):
        if degree not in (h, h + 3):
            continue
        found = passive(h, slots, p) & rows[s]
        assert s >= 2 or not found
        tests.update((s, complement(w)) for w in found)
    print("targets", h, *(sum(k == s for k, _ in tests) for s in range(5)))
    return sorted(tests)


def rebuild(prime, pure_python):
    here = Path(__file__).resolve().parent
    odd = here.parents[2] / "odd"
    sys.path[:0] = [str(here / "labelled"), str(odd / "sextic"), str(odd / "quartic")]
    import algebra as a
    import replay

    a.P = prime
    import marked
    import transport

    if not pure_python:
        import speed
        from test import compare_hooks

        compare_hooks(a, marked, speed)

    for name, size in (
        ("forms", 65536),
        ("project", 16384),
        ("interchange", 8192),
        ("product", 1024),
    ):
        fn = lru_cache(size)(getattr(marked, name).__wrapped__)
        setattr(marked, name, fn)
        if hasattr(transport, name):
            setattr(transport, name, fn)

    class Sweep(transport.Labelled):
        def __init__(self, h, tests):
            self.cases = tests
            super().__init__(h, (9,) * 5, max(n for n, _ in self.cases))

        @lru_cache(32768)  # noqa: B019
        def allowed(self, label, w):
            for n, t in self.cases:
                r = n - label
                if r < 0 or sum(t) - sum(w) < 2 * r:
                    continue
                if not r and w != t:
                    continue
                if any(i > j for i, j in zip(w, t)):
                    continue
                if sum(max(0, t[i + r] - w[i]) for i in range(5 - r)) <= r:
                    return True
            return False

        def trim(self, base, m, label, known):
            for n, t in self.cases:
                assert label != n or t not in known, (label, t)
            return super().trim(base, m, label, known)

    base = replay.quadratic(False)
    for h in range(5):
        tests = targets(h, base[0])
        if tests:
            sweep = Sweep(h, tests)
            sweep.step(base)
            sweep.allowed.cache_clear()
        print("done", h, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prime", type=int, choices=(1009, 1013), default=1009)
    parser.add_argument("--python", action="store_true")
    args = parser.parse_args()
    rebuild(args.prime, args.python)
