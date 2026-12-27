"""Sparse angular contraction at degrees 30, 38, 62 and 70. Compiler and GMP required."""

import ctypes as ct
import os
import sys
from fractions import Fraction as F
from functools import cache
from itertools import islice
from math import factorial, lcm, prod
from operator import index
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
from time import monotonic

from flint import fmpq

sys.path.insert(0, str(Path(__file__).resolve().parent))
from soft_pairs import angles, star


@cache
def build():
    root = Path(__file__).resolve().parent
    cmd = [
        os.environ.get("CXX", "c++"),
        "-std=c++20",
        "-O3",
        "-shared",
        "-fPIC",
        str(root / "angular.cpp"),
    ]
    if sys.platform == "darwin":
        cmd += ["-I/opt/homebrew/include", "-L/opt/homebrew/lib"]
    with TemporaryDirectory() as d:
        so = Path(d) / "angular.so"
        run([*cmd, "-lgmpxx", "-lgmp", "-o", str(so)], check=True)
        lib = ct.CDLL(str(so))
    ptr = ct.c_void_p
    I = ct.c_int
    txt = ct.c_char_p
    ip = ct.POINTER(I)
    for name, res, args in [
        ("new", ptr, [I, I]),
        ("close", None, [ptr]),
        ("size", ct.c_long, [ptr]),
        ("add", ct.c_long, [ptr, I, ip, ip, I, I, txt, ct.c_long, txt]),
        ("tables", None, [ptr, ip]),
        ("star", I, [ptr, I, I, I, I, txt]),
        ("integral", I, [ptr, txt]),
    ]:
        f = getattr(lib, "angular_" + name)
        f.restype = res
        f.argtypes = args
    return lib


@cache
def row(k33, key, total):
    p = (key >> 10 & 31, key >> 5 & 31, key & 31)
    if key > 32767:
        return [(tuple(2 * i for i in p), prod(factorial(i - 1) for i in p))], 1
    s, d = star(k33, p, F(total, 4))
    return [(tuple(map(int, k)), int(w)) for k, w in s.terms()], d


class Collector:
    """Accumulate convergent prism or K3,3 periods, then take the two moments.

    Always use as a context manager. Optional batch_limit caps resident bins
    up to one extra block of 65536 terms. len(self) counts only resident bins.
    """

    def __init__(self, k33, trace=False, batch_limit=None, *, total=62):
        self.total = index(total)
        if self.total not in (30, 38, 62, 70):
            raise ValueError("expected total power 30, 38, 62 or 70")
        if batch_limit is not None and index(batch_limit) < 1:
            raise ValueError("positive batch limit required")
        self.lib = build()
        self.k33 = bool(k33)
        self.trace = trace
        self.batch_limit = batch_limit
        self.obj = None
        self.counts = {}
        self.n = 0
        self.start = monotonic()
        self.closed = False

    def __enter__(self):
        if self.obj or self.closed:
            raise RuntimeError("use a fresh collector")
        self._open()
        return self

    def _open(self):
        self.obj = self.lib.angular_new(self.k33, self.total)
        if not self.obj:
            raise MemoryError("angular_new")

    def _close(self):
        if self.obj:
            self.lib.angular_close(self.obj)
        self.obj = None

    def __exit__(self, *args):
        self._close()
        self.closed = True

    def info(self, *a):
        if self.trace:
            print(round(monotonic() - self.start, 3), *a, flush=True)

    def __len__(self):
        if not self.obj:
            raise RuntimeError("inactive collector")
        return self.lib.angular_size(self.obj)

    def add(self, z, order, offset, missing, scale=1, width=16):
        """Read a FLINT integer polynomial, with one variable per entry of order."""

        def blocks(n, w):
            if z.context().nvars() != n:
                raise ValueError("wrong number of variables")
            inp = iter(z.terms())
            while True:
                buf = b"".join(
                    bytes(a) + int(b).to_bytes(w, "little", signed=True)
                    for a, b in islice(inp, 65536)
                )
                if not buf:
                    return
                yield buf

        return self._collect(blocks, order, offset, missing, scale, width)

    def add_file(self, path, order, offset, missing, scale=1, width=16):
        """Each record has len(order) power bytes then a signed little-endian integer."""

        def blocks(n, w):
            with Path(path).open("rb") as stream:
                while buf := stream.read((n + w) * 65536):
                    yield buf

        return self._collect(blocks, order, offset, missing, scale, width)

    def _collect(self, blocks, order, offset, missing, scale, width):
        if not self.obj:
            raise RuntimeError("inactive collector")
        order = tuple(map(index, order))
        offset = tuple(map(index, offset))
        n = len(order)
        width = index(width)
        missing = index(missing)
        if not (
            0 <= missing < 9
            and n == len(set(order))
            and set(order) <= set(range(9)) - {missing}
        ):
            raise ValueError("invalid edge order")
        if (
            len(offset) != 9
            or not all(0 <= v <= self.total // 4 for v in offset)
            or not 1 <= width <= 1024
        ):
            raise ValueError("invalid offsets or coefficient width")
        R = (ct.c_int * n)(*order)
        A = (ct.c_int * 9)(*offset)
        weight = str(index(scale)).encode()
        count = 0
        try:
            for buf in blocks(n, width):
                k = self.lib.angular_add(
                    self.obj, n, R, A, missing, width, buf, len(buf), weight
                )
                if k < 0:
                    reason = {
                        -1: "truncated record",
                        -2: f"power outside 1..{self.total // 4}",
                        -3: "bad total power",
                        -4: "nonintegrable star",
                    }.get(k, "integer accumulation failed")
                    raise ValueError(f"angular input after {count} records: {reason}")
                count += k
                if self.batch_limit is not None and len(self) >= self.batch_limit:
                    self._flush()
                    self._open()
        except BaseException:
            self.__exit__()
            raise
        self.n += count
        self.info("input", count, "total", self.n, "resident bins", len(self))
        return count

    def _flush(self):
        req = (ct.c_int * 65536)()
        self.lib.angular_tables(self.obj, req)
        rows = {i: row(self.k33, i, self.total) for i, b in enumerate(req) if b}
        if not rows:
            self._close()
            return
        den = lcm(*(d for terms, d in rows.values()))
        self.info("star rows", len(rows))
        for key, (v, d) in rows.items():
            scale = 1 if key >= 32768 else den // d
            for e, c in v:
                if self.lib.angular_star(self.obj, key, *e, str(c * scale).encode()):
                    raise ValueError("invalid shifted star")
        stars = 2 + int(self.k33)
        with TemporaryDirectory() as td:
            tmp = Path(td) / "total"
            if self.lib.angular_integral(self.obj, bytes(tmp)):
                raise ValueError("failed angular reduction")
            counts = {}
            for line in tmp.read_text().splitlines():
                a, b, c, v = map(int, line.split())
                powers = tuple(
                    sorted((self.total // 4 + 1) * stars - h for h in (a, b, c))
                )
                counts[powers] = counts.get(powers, 0) + v
        common = den**stars
        for k, v in counts.items():
            self.counts[k] = self.counts.get(k, 0) + fmpq(v, common)
        self.info("angular classes", len(self.counts))
        self._close()

    def integral(self):
        """Finish accumulation. Return the coefficients of pi^2 and pi^4, in order."""
        if not self.obj:
            raise RuntimeError("inactive collector")
        try:
            self._flush()
            answer = angles(
                {k: v for k, v in self.counts.items() if v}, F(self.total, 4)
            )
            self.info("done")
            return answer
        finally:
            self.__exit__()
