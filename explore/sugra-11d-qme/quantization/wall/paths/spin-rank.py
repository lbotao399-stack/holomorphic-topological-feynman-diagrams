"""First Clifford family at total degree 21. See spin-kernel.md."""

import importlib.util
import os
import subprocess
import sys
import tempfile
from functools import lru_cache
from itertools import combinations, product
from pathlib import Path

here = Path(__file__).resolve().parent
wall = Path(sys.argv[1]) if len(sys.argv) == 2 else here.parent
spec = importlib.util.spec_from_file_location("pairrank", wall / "pairrank.py")
pairrank = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pairrank)

# The labels 1,2 are even and 0 is the odd tail.
types = [
    (k, x, y)
    for k in range(2, 6)
    for x in range(3)
    for y in range(x, 3)
    if not (x == y and ((k % 2 and x == 0) or (k % 2 == 0 and x > 0)))
]


@lru_cache(None)
def paths(e, start=0):
    if e == 0:
        return [()]
    if e < 0:
        return []
    return [
        ((k, x, y),) + others
        for i, (k, x, y) in enumerate(types[start:], start)
        if k - 1 <= e
        for others in paths(e - k + 1, i)
    ]


def distributions(m, h):
    for r2 in range((2 + m - h) // 2 + 1):
        for r4 in range((2 + m - h - 2 * r2) // 4 + 1):
            for v in paths(2 + m - h - 2 * r2 - 4 * r4):
                tail, i1, i2 = [
                    sum((i == u) + (j == u) for k, i, j in v) for u in range(3)
                ]
                n = (34 - 2 * m + tail - i1 - i2) // 2
                if n < 0 or n > 15:
                    continue
                for a, b in product(range(6), repeat=2):
                    c = n - a - b
                    if c < 0 or c > 5:
                        continue
                    b2 = 17 - 2 * m - i2 - b - 2 * c
                    if b2 < 0:
                        continue
                    assert i1 + 2 * a + b == 17 + tail + b2
                    yield (r2, r4), (a, b, c), v, b2


def retain(profile, h, order):
    (r, s), x, v, b2 = profile
    n = 8 + h
    cols = list(x) + [k for k, _, _ in v] + [2] * r + [4] * (s + h)
    strips = 1 + r + s + h
    need = 5 * n - sum(cols) - b2 - order
    if b2 > n or need < 0 or need > n * strips:
        return False
    # Keep z unknown strips, deleting either or both of the two known ones.
    known = sorted([b2, order], reverse=True)
    for z in range(strips + 1):
        for drop in range(3):
            rows = 5 - (strips - z) - drop
            if rows <= 0:
                continue
            room = (
                sum(min(rows, k) for k in cols) + sum(known[drop:]) + min(need, z * n)
            )
            if room < rows * n:
                return False
    return True


def enumerate_cases():
    cases = {}
    for m in range(9):
        for h in range(6):
            profiles = list(distributions(m, h))
            for order in range((m + 1) % 2, h + 9, 2):
                if m - order > 5:
                    continue
                chosen = [item for item in profiles if retain(item, h, order)]
                if chosen:
                    cases[m, h, order] = chosen
    assert min(k[0] for k in cases) >= 3
    assert {(m, h) for m, h, d in cases if d == 1 and m < 6} == {(4, 4)}
    assert {(m, h) for m, h, d in cases if not d} == {(5, 3), (5, 4), (5, 5)}
    print("m h order profiles (orders with zero profiles omitted)")
    for (m, h, d), profiles in sorted(cases.items()):
        if d > 1 or (d == 1 and m >= 6):
            continue
        print(m, h, d, len(profiles))
        for cyc, x, v, b in profiles:
            print(" currents", cyc, "singles", x, "longer", v, "B2", b)
            assert cyc == ((1, 0) if h == 3 else (0, 0))
    print("minimum m", min(k[0] for k in cases))
    return cases[5, 4, 0]


def column(mu, h):
    for t in combinations(range(5), h):
        v = tuple(j + (i in t) for i, j in enumerate(mu + (0,) * (5 - len(mu))))
        if v == tuple(sorted(v, reverse=True)):
            yield tuple(j for j in v if j)


def candidates(profiles):
    for (r, s), x, v, b2 in profiles:
        assert r == s == 0
        shapes = {()}
        for k in x + tuple(i for i, u, w in v):
            shapes = {mu1 for mu in shapes for mu1 in column(mu, k)}
        shapes = {mu1 for mu in shapes for mu1 in pairrank.hor(mu, b2) if len(mu1) <= 5}
        for mu in shapes:
            for b1 in range(13):
                for mu1 in pairrank.hor(mu, b1):
                    if len(mu1) > 5:
                        continue
                    y = tuple(8 - i for i in reversed(mu1 + (0,) * (5 - len(mu1))))
                    assert y[0] >= 5
                    if y[-1] > 0 or -sum(i for i in y if i < 0) > 4 or sum(y) < 4:
                        continue
                    yield y


def run(path, source, data):
    exe = path / source.stem
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-O3",
            "-std=c++17",
            str(source),
            "-o",
            str(exe),
        ],
        check=True,
    )
    for args, lines in data:
        result = subprocess.run(
            [str(exe), *args], input=lines, text=True, capture_output=True, check=True
        )
        yield result.stdout.splitlines()


def four(path, profiles):
    ss = pairrank.shifts(4)
    tasks = {}
    for y in sorted(set(candidates(profiles))):
        value = pairrank.size(y, ss, 4)
        if not value:
            continue
        assert y[3] > 0 and y[4] <= 0
        tasks[y[:4] + (-y[4], 0)] = value
    cases = len(tasks)
    data = "".join(" ".join(map(str, k + (d,))) + "\n" for k, d in tasks.items())
    # Enable the independent-momentum test also at e1>0, e2=0.
    src = (wall / "pairrank.cpp").read_text()
    marker = "mode <= (e2 > 0)"
    assert src.count(marker) == 1
    tmp = path / "four.cpp"
    tmp.write_text(src.replace(marker, "mode <= (e2 > 0 || (N == 4 && e1 > 0))"))
    (lines,) = run(path, tmp, [([], data)])
    total = outgoing = 0
    for line in lines:
        row = tuple(map(int, line.split()))
        d, a, b, gap = row[6:]
        assert tasks.pop(row[:6]) == d == b and not a and not gap
        total += d
        outgoing += b
    assert not tasks
    print("C4 prime 127 sectors dimension rank", cases, total, outgoing)


def five(path):
    ss = pairrank.shifts(5)
    weights = [(6, 6, 6, 4, 4), (6, 5, 5, 5, 5), (5, 5, 5, 5, 5)]
    sizes = [pairrank.size(x, ss, 5) for x in weights]
    print("C5 dimensions", *sizes)
    primes = ["1009", "997"]
    tests = run(path, here / "spin-five.cpp", [([p], "") for p in primes])
    for p, lines in zip(primes, tests):
        (line,) = lines
        assert list(map(int, line.split())) == sizes
        print("C5 prime", p, "ranks", line)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        four(folder, enumerate_cases())
        five(folder)
