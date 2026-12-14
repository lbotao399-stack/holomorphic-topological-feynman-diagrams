"""Cyclic interpolation for the remaining positive or changing six-vertex disks."""

import argparse
import json
import subprocess
import sys
from functools import cache
from hashlib import sha256
from itertools import islice, permutations
from math import comb, prod
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from sympy import isprime, primitive_root
import factorial as f
import pentagon as p

here = p.here
groups = {
    256: [2033],
    1024: [539, 1022, 1101],
    2048: [555, 596, 1015, 1017, 1139, 1603, 2123],
    4096: [581, 1102, 1120, 1532],
    8192: [
        983,
        988,
        1004,
        1069,
        1093,
        1095,
        1593,
        1600,
        1627,
        1677,
        1722,
        1724,
        1815,
        1835,
    ],
    16384: [1126, 1620, 1621],
}
orders = {i: t for t, ids in groups.items() for i in ids}


@cache
def records(name):
    return json.loads((here / (name + ".json")).read_text())


@cache
def disks():
    marks = records("signs")["classes"]
    keep = {
        i
        for j, r in records("disk_map")["classes"].items()
        if r["cut"] == "irreducible"
        for typ in ("positive", "changing")
        for i in marks[j].get(typ, [])
    }
    for name in ("signed1095", "signed1196"):
        keep.difference_update(map(int, records(name)))
    keep.remove(1153)
    assert keep == set(orders) and len(keep) == 32
    return sorted(keep)


def columns(i):
    return f.setup(i)[2]


@cache
def primes():
    return list(
        islice((q for q in range(2**30 - 16383, 10**9, -16384) if isprime(q)), 9)
    )


def graph(i, cuts=False):
    T, w, H, I, _ = f.setup(i)
    edges = p.rp.lf.dm.tri.diags(T)
    assert sorted(edges) == list(edges) and all(u < v for u, v in edges)
    u = [s - sum(v in e for e in edges) for v, s in enumerate((5, 7, 6))]
    assert all(0 <= a <= 5 for a in u) and all(0 <= a <= 8 + int(cuts) for a in w)
    assert 9 - int(cuts) <= len(H) <= 11 and sum(u) == len(H)
    S = set(I)
    assert max(I.count(k) for k in S) <= 2 + int(cuts)
    centers = sorted(set(range(6)) - S)
    assert any(
        all(tuple(sorted(pair)) in H for pair in zip(centers, t))
        for t in permutations(sorted(S), len(centers))
    )
    return edges, u + w, p.rp.lf.dm.tri.orientation(T)


def parameters(i, order=None, cuts=False):
    edges, w, sign = graph(i, cuts)
    qs = primes()
    data = [
        *(j for e in edges for j in e),
        *w,
        orders[i] if order is None else order,
        sign,
        len(qs),
        *(x for q in qs for x in (q, primitive_root(q))),
    ]
    return " ".join(map(str, data)).encode()


def height():
    h = comb(17, 6) * 15 * 484**3 * 28**11 * 6 * 2**5 * 3**16 * 64**18 * 8**9 // 2**16
    assert h + 32768 < prod(primes())
    return h


def build(path, scalar=False):
    p.kernel(path, 123)
    header = path / "kernel.h"
    src = header.read_text()
    src = (
        src.split("constexpr int prime =")[0]
        + '}\n#include "fastfield.hpp"\nnamespace {\nusing Row ='
        + src.split("using Row =")[1]
    )
    src = src.replace(".v)", ".nonzero())")
    assert src.count(".nonzero()") == 4
    header.write_text(src)
    exe = path / "atlas_grid"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-O3",
            "-DATLAS_SCALAR" if scalar else "-march=native",
            "-I",
            str(here),
            "-I",
            str(path),
            str(here / "atlas.cpp"),
            "-o",
            str(exe),
        ],
        check=True,
    )
    return exe


def compute(path, i, exe, order=None, cuts=False):
    data = parameters(i, order, cuts)
    temporary = path / f"{i}.bin.zst.tmp"
    log = path / f"{i}.working"
    with temporary.open("wb") as out, log.open("wb") as err:
        with subprocess.Popen(
            ["zstd", "-T1", "-5", "-c"], stdin=subprocess.PIPE, stdout=out
        ) as pack:
            subprocess.run(
                [str(exe)], input=data, stdout=pack.stdin, stderr=err, check=True
            )
            pack.stdin.close()
            assert pack.wait() == 0
    temporary.replace(path / f"{i}.bin.zst")
    log.replace(path / f"{i}.log")


def load(path, i, order=None, cuts=False):
    H = columns(i)
    path = Path(path)
    lines = [x.split() for x in (path / f"{i}.log").read_text().splitlines()]
    assert (
        lines[0][0] == "support"
        and lines[-2][0] == "lift"
        and lines[-1][0] == "factorial"
    )
    count, m, low, high, blocks = map(int, lines[0][1:])
    assert m == (orders[i] if order is None else order) and blocks == (high + 15) // 16
    checks = [list(map(int, line[1:])) for line in lines if line[0] == "checked"]
    assert [q for q, t in checks] == primes()
    terms, mn, mx = map(int, lines[-2][1:])
    size, mass, total = map(int, lines[-1][1:])
    assert -32768 < mn <= mx < 32768
    target = next(t[str(i)] for t in records("factorial").values() if str(i) in t)
    assert total == target["value"]
    digest = sha256()
    # Verify in bounded batches, including the value at unit r and H.
    cols = len(H) + 7
    d = np.array([1 + sum(j in e for e in H) for j in range(6)], dtype=np.int64)
    n = weight = at_one = 0
    prev = 1 << 63
    with subprocess.Popen(
        ["zstd", "-dc", str(path / f"{i}.bin.zst")], stdout=subprocess.PIPE
    ) as proc:
        while b := proc.stdout.read(4 * cols * 8192):
            digest.update(b)
            v = np.frombuffer(b, dtype="<i4").reshape(-1, cols)
            a = v[:, :-1].astype(np.int64)
            u = v[:, -1].astype(np.int64)
            assert (
                (u != 0).all()
                and (a >= 0).all()
                and (a[:, -6:] <= 4).all()
                and (a <= 8 + int(cuts)).all()
            )
            assert (a.sum(axis=1) == 27 - len(H)).all()
            key = np.zeros(len(v), dtype=np.int64)
            for k, row in enumerate(a.T):
                key = (key << (4 if k < len(H) else 3)) + row
            assert int(key[0]) < prev and (np.diff(key) < 0).all()
            prev = int(key[-1])
            n += len(v)
            weight += int(abs(u).sum())
            q = np.prod(d ** a[:, -6:], axis=1)
            at_one += sum(int(x) * int(y) for x, y in zip(q, u))
        assert proc.wait() == 0
    assert (n, weight, at_one) == (size, mass, total)
    return dict(
        interior_edges=len(H),
        candidates=count,
        order=m,
        frequency_sizes=[low, high],
        trials=[t for q, t in checks],
        verified_samples=len(checks) * m * blocks * 16,
        lift_terms=terms,
        lift_extrema=[mn, mx],
        factorial_terms=n,
        factorial_absolute_sum=mass,
        unit_value=total,
        sha256=digest.hexdigest(),
    )


def verify(path, cached=False, scalar=False, only=None):
    path = Path(path).resolve()
    path.mkdir(exist_ok=True, parents=True)
    h = height()
    if not cached:
        exe = build(path, scalar)
    out = {}
    for i in disks():
        if only is not None and i not in only:
            continue
        graph(i)
        if not cached:
            compute(path, i, exe)
        out[str(i)] = load(path, i)
        print(i, out[str(i)]["sha256"], file=sys.stderr, flush=True)
    return dict(primes=primes(), height=h, disks=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", nargs="?")
    parser.add_argument("--cached", action="store_true")
    parser.add_argument("--scalar", action="store_true")
    parser.add_argument("--only", nargs="+", type=int, choices=sorted(orders))
    args = parser.parse_args()
    with TemporaryDirectory() as d:
        print(
            json.dumps(
                verify(args.path or d, args.cached, args.scalar, args.only), indent=2
            )
        )
