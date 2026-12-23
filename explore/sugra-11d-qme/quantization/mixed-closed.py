"""Single-letter coefficients for the normalized mixed scalar differential."""

import math
import sys
from collections import defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path

q = run_path(str(Path(__file__).with_name("mixed-regular.py")))


def build(check=False):
    mod = q["MOD"]
    inv = q["inv"]
    a = q["THREE_HALF"]

    @cache
    def choose(x, n):
        return math.prod((x - i) * inv(i + 1) % mod for i in range(n)) % mod

    @cache
    def rise(j, r):
        return math.prod((a + j + i) % mod * inv(i + 1) % mod for i in range(r)) % mod

    @cache
    def factor(j, r):
        return choose(-a, j) * inv(a) * rise(j, r) % mod

    @cache
    def multiplier(l, n, r):
        return (
            (a - l) * choose(a, l) * l * math.factorial(n - 2) * inv(rise(-l, r)) % mod
        )

    # Ordered monomials in the independent b variables. Inserting another
    # occurrence of a repeated index gives the new factorial divisor.
    @cache
    def words(j, r, n, floor, mult):
        if n == 0:
            return [((), 1)] if j == 0 and r == 0 else []
        if n == 1:
            key = (j, r)
            if key < floor or r < 2:
                return []
            return [
                ((key,), factor(j, r) * (inv(mult + 1) if key == floor else 1) % mod)
            ]
        out = []
        for i in range(floor[0], j // n + 1):
            start = floor[1] if i == floor[0] else 2
            stop = r // n if n * i == j else r - 2 * (n - 1)
            for l in range(start, stop + 1):
                key = (i, l)
                count = mult + 1 if key == floor else 1
                f = factor(i, l) * inv(count) % mod
                for tail, k in words(j - i, r - l, n - 1, key, count):
                    out.append(((key,) + tail, f * k % mod))
        return out

    # Formula (1) in mixed-closed.md. No inverse-potential recursion.
    def limited_moment(r, m, N):
        if r < 2 or 2 * m < r + 2 or N < 1:
            return
        if m >= r:
            yield ((m - r, r),), 1
            return
        l = r - m
        for n in range(l + 1, min(r // 2, N) + 1):
            scale = multiplier(l, n, r)
            for mon, val in words(n - 1 - l, r, n, (0, 2), 0):
                yield mon, scale * val % mod

    if check:
        tested = 0
        for r in range(2, 19):
            for m in range(r + 4):
                got = {z: k for z, k in limited_moment(r, m, r // 2) if k}
                assert got == q["moment"](r, m)
                tested += 1
        print("independent moment comparisons", tested)
        return
    stream = iter(map(int, sys.stdin.read().split()))
    flag = next(stream)
    assert flag in [4, 5]

    def cost(x):
        return x.count((0, 2)) if flag == 4 else 2 * x.count((0, 2)) + x.count((0, 3))

    calls = []
    for d in range(4):
        assert next(stream) == d
        h = next(stream)
        calls.append([tuple(next(stream) for _ in range(4)) for i in range(h)])
    ids = [{(j, r): i for i, (j, r, _, _) in enumerate(v)} for v in calls[:2]]
    # Keep every factor that can fit in a requested substitution.
    length = max(
        s + int(d % 2 == 0) for d, items in enumerate(calls) for j, r, s, c in items
    )
    A = (0, 2)
    X = (2, 0)

    def moment(r, m):
        return dict(limited_moment(r, m, length))

    q["d_odd"].__wrapped__.__globals__.update(moment=moment)

    # The same planar action and two compensators as in mixed-regular.py.
    # A commuting substitution can contain at most step+1 moments.
    def limited_even(j, r, step, has_x):
        m = j + r
        coords = [X] if has_x else ids[1].keys()
        action = q["action"]
        for p, s in coords:
            if p + s > j + step + 2 or p + 2 * s > 2 * m - r + 1:
                continue
            u = r + p - 1
            v = m - s + 1
            f = -action(p, s, u, v)
            out = defaultdict(int)
            for mon, k in limited_moment(u, v, step + 1):
                out[mon] = k * f
            for w in (0, 1):
                if p - w < 2:
                    continue
                for l in range(1, m + 1):
                    if 2 * (m - l + 1) < r + w + 1 or r + w - 1 < 2:
                        continue
                    if 2 * (l - s + 1) < p - w + 2:
                        continue
                    f = (
                        -action(p, s, p - w, l - s + 1)
                        * inv(l + a * w)
                        * action(w, l, r + w - 1, m - l + 1)
                        % mod
                    )
                    for mon1, k1 in limited_moment(p - w, l - s + 1, step):
                        mask = f * k1 % mod
                        for mon2, k2 in limited_moment(
                            r + w - 1, m - l + 1, step + 1 - len(mon1)
                        ):
                            out[tuple(sorted(mon1 + mon2))] += mask * k2
            for mon, k in out.items():
                if k % mod:
                    yield (((p, s),), mon, k % mod)

    write = q["write"]
    # Kinds 0 and 1 give the part without x, and kinds 2 and 3 retain x.
    for d, items in enumerate(calls):
        total = 0
        odd = d % 2
        src = q["d_odd"] if odd else q["d_even"]
        for j, r, s, c in items:
            data = [0]
            if s >= 0:
                for ext, mon, k in src(j, r) if odd else limited_even(j, r, s, d // 2):
                    if int(X in ext) != d // 2:
                        continue
                    pow_a = mon.count(A)
                    if cost(mon) > c or len(mon) > s + 1 - odd:
                        continue
                    if any(v != X and v not in ids[1] for v in ext) or any(
                        v != A and v not in ids[0] for v in mon
                    ):
                        continue
                    ec = [ids[1][v] for v in ext if v != X]
                    mc = [ids[0][v] for v in mon if v != A]
                    data.extend((pow_a, k, len(ec), *ec, len(mc), *mc))
                    data[0] += 1
            total += data[0]
            write(data)
        print("terms", d, total, file=sys.stderr, flush=True)


if __name__ == "__main__":
    build(sys.argv[1:] == ["--check"])
