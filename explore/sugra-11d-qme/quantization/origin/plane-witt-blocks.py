"""The two remaining Witt layers with alternating transverse inputs."""

import os
import shlex
import subprocess
import tempfile
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import factorial
from pathlib import Path
from runpy import run_path


def forms(n):
    return sum(1 for k in range(3, n + 1, 3) if not (n - k) % 2) + int(
        n >= 0 and not n % 2
    )


def coeff(d, cyc):
    if d < 0:
        return 0
    a = [1] + [0] * d
    for j in cyc:
        for k in range(j, d + 1):
            a[k] += a[k - j]
    return a[d]


@cache
def fixed(m, d, e):
    """Simultaneous invariants in the centered moment quotient."""
    s = 0
    for g in permutations(range(m)):
        c = []
        for i in range(m):
            j = g[i]
            length = 1
            while j > i:
                j = g[j]
                length += 1
            if j == i:
                c.append(length)
        for mask in range(1 << m):
            z = sum(j for j in range(m) if mask >> j & 1)
            pp = coeff(d - z, c) - coeff(d - z - 1, c)
            s += (-1) ** mask.bit_count() * pp * coeff(e - mask.bit_count(), c)
    assert s % factorial(m) == 0
    return s // factorial(m)


def one(m, d, e):
    """Subtract the known restrictions to at least two distinct positions."""
    n = fixed(m, d, e)
    if m == 3:
        return n - int(e % 2 == 0)
    assert m == 4
    n -= forms(e - 3) + forms(e - 5) * int(d >= 1)
    if e % 2 == 0:
        n -= d // 2 + 1
        n -= (e - 2) // 4 + int(e % 4 == 0 and d % 2 == 0)
    return n


def blocks(m, b, t):
    e = 30 + t

    def emit(mult, n, deg, shift):
        if not mult:
            return
        r = b + t
        a = [
            2 * k - k * (k - 1) // 2 + j + s
            for k, j, s in zip(n, deg, shift, strict=True)
        ] + [0] * t
        c = [
            (n[i] * n[j] if j < b else n[i] if i < b else 0)
            for i, j in combinations(range(r), 2)
        ]
        yield mult, (sum(a) - sum(c), tuple(a), tuple(c))

    if b == 1:
        for d in range((m - 1) * (m - 2) // 2 + 1):
            yield from emit(one(m, d, e), [m], [e], [d])
    elif b == 2 and m == 3:
        if e % 2 == 0:
            yield from emit(1, [2, 1], [e, 0], [0, 0])
    elif b == 2 and m == 4:
        for i in (0, 1):
            yield from emit(forms(e - 3 - 2 * i), [3, 1], [e, 0], [i, 0])
        if e % 2 == 0:
            for j in range(2, 1 + e // 2, 2):
                yield from emit(1, [2, 2], [e - j, j], [0, 0])
    elif b == 3 and m == 4:
        if e % 2 == 0:
            yield from emit(1, [2, 1, 1], [e, 0, 0], [0, 0, 0])
    else:
        raise AssertionError()


def data(tt, base):
    ops = []
    for q in range(1, 5):
        for k in base["gon"](q):
            for a, poly in base["operators"](q, k).items():
                for w, c in poly.items():
                    ops.append((k, a, c, len(w), *w))
    print(len(ops), file=tt)
    for x in ops:
        print(*x, file=tt)
    for m in [3, 4]:
        for r in range(1, 11 - m):
            for b in range(1, min(r, m - 1) + 1):
                ss = Counter()
                for mult, key in blocks(m, b, r - b):
                    assert mult > 0
                    ss[key] += mult
                print(m, r, b, len(ss), file=tt)
                for (L, x, c), mult in sorted(ss.items()):
                    print(mult, L, *x, *c, file=tt)


def run():
    if not __debug__:
        raise RuntimeError("Assertions required")
    src = Path(__file__).with_name("plane-witt.py")
    base = run_path(str(src))
    print("Single-position multiplicities by centered degree")
    for m in [3, 4]:
        n = (m - 1) * (m - 2) // 2
        for e in range(30, 40 - m):
            arr = [one(m, d, e) for d in range(n + 1)]
            assert min(arr) >= 0
            assert all(not one(m, d, e) for d in range(n + 1, n + 4))
            print(m, e, *arr)
    with tempfile.TemporaryDirectory() as td:
        exe = Path(td) / "ranks"
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-O2",
                "-std=c++20",
                str(src.with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with tempfile.TemporaryFile(mode="w+") as tt:
            data(tt, base)
            tt.seek(0)
            log = subprocess.run(
                [str(exe)], stdin=tt, capture_output=True, text=True, check=True
            ).stdout
    print("m r b profiles peak variables rank_in rank_out upper")
    bounds = Counter()
    total = 0
    for line in log.splitlines():
        m, r, b, n, peak, dim, rank_in, rank_out, bound = map(int, line.split())
        assert m in (3, 4) and r <= 10 - m and b <= min(m - 1, r)
        assert 0 <= peak <= dim <= n * peak
        assert rank_in + rank_out <= dim and (bound == 0) == (dim == rank_in + rank_out)
        bounds[m] += bound
        total += 1
        print(line)
    assert total == sum(min(r, m - 1) for m in [3, 4] for r in range(1, 11 - m))
    assert bounds == {3: 61, 4: 481}
    print("Bounds", bounds[3], bounds[4], "sum", sum(bounds.values()))


if __name__ == "__main__":
    run()
