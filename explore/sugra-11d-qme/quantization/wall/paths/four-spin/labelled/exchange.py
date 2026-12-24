"""Independent antisymmetric multiplicities by the exterior Pieri rule."""

from collections import Counter
from itertools import combinations
from pathlib import Path
import sys


def vertical(v, n):
    for slots in combinations(range(5), n):
        w = tuple(x + (i in slots) for i, x in enumerate(v))
        if all(i >= j for i, j in zip(w, w[1:])):
            yield w


def check(prime):
    here = Path(__file__).resolve().parent
    odd = here.parents[3] / "odd"
    sys.path[:0] = [str(here), str(odd / "sextic"), str(odd / "quartic")]
    import algebra as a

    a.P = prime
    import replay
    from pair import exchange
    from flint import nmod_mat

    parts = replay.quadratic(False)[0]
    for j in parts:
        count = plus = minus = 0
        for v in parts[j]:
            paths = Counter(w for u in vertical(v, 2) for w in vertical(u, 2))
            alt = Counter(w for u in vertical(v, 3) for w in vertical(u, 1))
            alt.subtract(vertical(v, 4))
            assert not -alt and not (alt - paths)
            for w, n in paths.items():
                mids, z = exchange(v, w)
                assert len(mids) == n
                r = nmod_mat(
                    [[int(i == k) - z[i][k] for k in range(n)] for i in range(n)],
                    prime,
                ).rank()
                assert r == alt[w], (v, w, r, alt[w])
                count += 1
                plus += n - r
                minus += r
        print("degree", j, "blocks", count, "symmetric", plus, "alternating", minus)
        exchange.cache_clear()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    p = int(sys.argv[1])
    assert p in (1009, 1013)
    check(p)
