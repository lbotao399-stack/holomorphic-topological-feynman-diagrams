"""Active two-form or four-form action on four-quadratic restrictions."""

import runpy
import subprocess
import tempfile
from itertools import pairwise, product
from pathlib import Path

assert __debug__
here = Path(__file__).resolve().parent
paths = here.parent
coupled = paths / "coupled-nine"
data = runpy.run_path(str(here / "fifth-weights.py"))
gen, target, inter, pure = (data[k] for k in ("gen", "target", "inter", "pure"))


def polynomial(n, t, pot):
    if not pot:
        return data["polynomial"](n, t)
    # One covector times momentum degree l, modulo degree l+1.
    out = 0
    for h, c in gen(n, 0)[1].items():
        if not c:
            continue
        if inter(h, t):
            out -= c
        for i in range(5):
            if i > 0 and h[i] == h[i - 1]:
                continue
            a = list(h)
            a[i] -= 1
            if inter(a, t):
                out += c
    return out


def directions(pot):
    seen = set()
    for h in gen(4, 0)[0]:
        for v in product(*(range(i, j + 1) for i, j in pairwise(h))):
            for i in range(4):
                u = list(v)
                u[i] += -1 if pot else 1
                if u == sorted(u):
                    seen.add(tuple(u))
    for v in sorted(seen):
        if -v[0] < 3 + pot:
            continue
        lo = max(4 + 3 * pot + sum(v), -v[0], 9 + 2 * pot + v[0])
        if lo > 8 + pot:
            continue
        t = [target(j, v, pot, 0) for j in (3, 4)]
        if not t[-1][1]:
            continue
        yield v, t, lo


def program():
    for n in (2, 3, 4, 5):
        for w, t in pure(n):
            if n == 5 and -w[0] - w[1] < 4:
                continue
            yield (n, *w, *t)
    yield (0,)
    for pot in (1, 0):
        rows = list(directions(pot))
        yield (pot, len(rows))
        for v, t, lo in rows:
            yield (*v, lo, *t[0], *t[1])
            for d in range(lo, 9 + pot):
                w = (-d,) + v
                h = [polynomial(j, w, pot) for j in (3, 4)]
                assert all(0 <= hh <= k for hh, (m, k) in zip(h, t))
                yield tuple(h)


def main():
    with tempfile.TemporaryDirectory() as folder:
        tmp = Path(folder)
        inp = "".join(" ".join(map(str, r)) + "\n" for r in program())
        for p in (1009, 1013):
            exe = tmp / "active"
            subprocess.run(
                [
                    "c++",
                    "-std=c++17",
                    "-O3",
                    f"-DPRIME={p}",
                    "-I",
                    coupled,
                    str(here / "active-current.cpp"),
                    "-o",
                    str(exe),
                ],
                check=True,
            )
            subprocess.run([exe], input=inp, text=True, check=True)


if __name__ == "__main__":
    main()
