"""Position systems, clipped modules and positive Witt boundary ranks."""

import os
import shlex
import subprocess
from contextlib import contextmanager
from itertools import combinations
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
src = here.parent
middle = run_path(str(src / "plane-ten-middle" / "middle.py"))
Profile = middle["Profile"]
prior = middle["prior"]
profiles = middle["profiles"]


@contextmanager
def build(body):
    with TemporaryDirectory() as path:
        cpp = Path(path) / body.name
        exe = cpp.with_suffix("")
        core = (src / "plane-witt.cpp").read_text().split("int main()")[0]
        assert core.count("W = 44") == 1
        cpp.write_text(core.replace("W = 44", "W = 88") + body.read_text())
        subprocess.run(
            [
                *shlex.split(os.environ.get("CXX", "c++")),
                "-O3",
                "-std=c++20",
                str(cpp),
                "-o",
                str(exe),
            ],
            check=True,
        )
        yield exe


def ranks(exe, prefix, jobs):
    data = prefix + "".join(
        " ".join(map(str, (len(p.a), p.s, p.q, p.D, *p.a, *p.c))) + "\n" for p in jobs
    )
    rows = subprocess.check_output([exe], input=data, text=True).splitlines()
    return {
        p: tuple(map(int, line.split())) for p, line in zip(jobs, rows, strict=True)
    }


def cut(p):
    # Retain all tails and clip the first nontail variable.
    n = len(p.a) - 1
    q = p.q
    if n < 4:
        return p
    K = (q + 1) * (3 * q + 2) // 2 + (n - 1) * (2 * q + 1) + (n - 1) * (n - 2) // 2 + 3
    if p.D <= K:
        return p
    assert p.s < n
    w = p._replace(c=(p.c[0] + p.D - K,) + p.c[1:])
    assert w.D == K
    return w


def pieces(p):
    """The clipped subcomplex, then all quotients at smaller first exponent."""
    u = cut(p)
    yield u
    if u == p:
        return
    edges = dict(zip(combinations(range(len(p.a)), 2), p.c, strict=True))
    # Edges to the removed variable still contribute to the other shifts.
    keep = (0, *range(2, len(p.a)))
    c = tuple(
        edges[i, j] + (edges[1, j] if i == 0 else 0) for i, j in combinations(keep, 2)
    )
    rest = p.a[2:]
    for d in range(u.D + 1, p.D + 1):
        v = p._replace(j=p.j - 1, a=(d + sum(c) + len(rest) - sum(rest), *rest), c=c)
        assert v.D == d and v.q == p.q
        if v.s == len(rest):
            yield v
        else:
            yield from pieces(v)
