"""Single-letter coefficients for the normalized mixed scalar differential."""

import sys
from collections import defaultdict
from functools import cache
from pathlib import Path
from runpy import run_path

q = run_path(str(Path(__file__).with_name("mixed-regular.py")))


def build():
    stream = iter(map(int, sys.stdin.read().split()))
    assert next(stream) == 4
    calls = []
    for d in range(4):
        assert next(stream) == d
        h = next(stream)
        calls.append([tuple(next(stream) for _ in range(4)) for i in range(h)])
    ids = [{(j, r): i for i, (j, r, _, _) in enumerate(v)} for v in calls[:2]]
    # Products never lower the A exponent or the number of commuting letters.
    length = max(
        s + int(d % 2 == 0) for d, items in enumerate(calls) for j, r, s, c in items
    )
    cap = max(c for items in calls for j, r, s, c in items)
    A = (0, 2)
    X = (2, 0)

    def mul(left, right):
        out = defaultdict(int)
        for k, v in left.items():
            if len(k) > length:
                continue
            for l, w in right.items():
                if len(k) + len(l) <= length and k.count(A) + l.count(A) <= cap:
                    out[tuple(sorted(k + l))] += v * w
        return {t: v % 1009 for t, v in out.items() if v % 1009}

    @cache
    def power(j, r, n):
        if n > length:
            return {}
        return q["power"](j, r, n)

    q["d_even"].__wrapped__.__globals__.update(power=power, times=mul)
    write = q["write"]
    # Kinds 0 and 1 give the part without x, and kinds 2 and 3 retain x.
    for d, items in enumerate(calls):
        total = 0
        odd = d % 2
        src = q["d_odd"] if odd else q["d_even"]
        for j, r, s, c in items:
            data = [0]
            if s >= 0:
                for ext, mon, k in src(j, r):
                    if int(X in ext) != d // 2:
                        continue
                    a = mon.count(A)
                    if a > c or len(mon) > s + 1 - odd:
                        continue
                    if any(v != X and v not in ids[1] for v in ext) or any(
                        v != A and v not in ids[0] for v in mon
                    ):
                        continue
                    ec = [ids[1][v] for v in ext if v != X]
                    mc = [ids[0][v] for v in mon if v != A]
                    data.extend((a, k, len(ec), *ec, len(mc), *mc))
                    data[0] += 1
            total += data[0]
            write(data)
        print("terms", d, total, file=sys.stderr, flush=True)


if __name__ == "__main__":
    build()
