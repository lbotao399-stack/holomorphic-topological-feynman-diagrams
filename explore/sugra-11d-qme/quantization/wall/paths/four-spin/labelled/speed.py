"""Check and accelerate one recoupling in marked.py."""

import ctypes as c
import os
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from functools import lru_cache
import marked
from algebra import P, qs, qt

original = marked.append
with TemporaryDirectory() as d:
    name = Path(d) / "hook.so"
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-O3",
            "-ftrapv",
            "-fPIC",
            "-shared",
            str(Path(__file__).with_name("hook.cpp")),
            "-o",
            str(name),
        ],
        check=True,
    )
    lib = c.CDLL(str(name))
run = lib.append_hook
run.restype = c.c_int
run.argtypes = [c.c_int, c.POINTER(c.c_int), c.POINTER(c.c_int)]
out = (c.c_int * (6 * 350))()


@lru_cache(65536)
def word(n):
    return tuple(j for j in range(5) for _ in range((n >> (5 * j)) & 31))


def helper(v, w, i, raw=None):
    if raw is None:
        return original(v, w, i)
    t = (*v, *w, i, len(raw), *(j for k, z in raw.items() for j in (*qs[k], z)))
    n = run(P, (c.c_int * len(t))(*t), out)
    f = {}
    for j in range(0, n * 6, 6):
        u, r, s, p, m, a = out[j : j + 6]
        f[qt[u, r, s], (*word(m), p)] = a
    assert len(f) == n
    return f


def check(v, w, i, raw=None):
    f = helper(v, w, i, raw)
    if raw is not None:
        a = original(v, w, i, raw)
        assert f == a, (v, w, i, raw, f, a)
    return f


marked.append = helper
