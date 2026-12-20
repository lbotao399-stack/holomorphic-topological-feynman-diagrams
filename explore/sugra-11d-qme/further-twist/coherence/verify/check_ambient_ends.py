"""Low-memory rank lower bounds for the ends of three planar complexes."""

import resource
import sys
from collections import Counter, defaultdict

from check_ham import boundary
from check_relative import add, dimensions, kill_raising, profiles, words


def guard():
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    if sys.platform != "darwin":
        rss *= 1024
    if rss > 180_000_000:
        raise MemoryError(rss)


def projected(r, n, prime, expected, needed):
    images = defaultdict(list)
    count = 0
    for pf in profiles(r):
        if len(pf) != n:
            continue
        guard()
        basis = kill_raising(pf, prime)[0]
        for w in basis:
            for y, c in boundary(w).items():
                degrees = tuple(a + b for a, b in y)
                if 2 not in degrees:
                    images[degrees].append((count, y, c))
            count += 1
    assert count == expected
    if count == 0:
        return 0
    order = sorted((len(words(pf)[0]), pf) for pf in images)
    pivots = {}
    for j, (size, pf) in enumerate(order, 1):
        guard()
        if size > 4500:
            raise ArithmeticError((r, n, size, len(pivots), needed))
        local = kill_raising(pf, prime)[1]
        rows = defaultdict(Counter)
        for index, y, c in images[pf]:
            for v, z in local.get(y, {}).items():
                rows[v][index] += c * z
        for row in rows.values():
            add({k: t % prime for k, t in row.items() if t % prime}, pivots, prime)
        if len(pivots) == needed:
            print(
                "r",
                r,
                "degree",
                n,
                "dim",
                expected,
                "rank",
                needed,
                "profiles",
                j,
                "largest",
                size,
                flush=True,
            )
            break
    assert len(pivots) == needed
    return len(pivots)


if __name__ == "__main__":
    for r, first in [(22, 14), (26, 15), (28, 14)]:
        dims = dimensions(r)
        for p in (251,):
            print("prime", p, flush=True)
            rank = 0
            for n in range(max(dims), first - 1, -1):
                dim = dims[n][-1]
                rank = projected(r, n, p, dim, dim - rank)
