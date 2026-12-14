"""Separate the two one-corner motions in each paired marked class."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import prod, lcm
from pathlib import Path
import subprocess
import sys
import numpy as np
import sympy as sy
import disk_map as dm
import star
import triangle_sign as ts
import cube_sign as cs

primes = [281474976710563, 281474976710399, 281474976710107]
den = 32 * 60**2 * 3780


def moments(k):
    # (sqrt(x)-x - sqrt(1-x)+(1-x))/3
    return (
        Q(2, 2 * k + 3)
        - Q(2, k + 2)
        - Q(2, 3) * prod(Q(2 * i, 2 * i + 3) for i in range(1, k + 1))
        + Q(1, k + 1)
    ) / 3


def data(row, j):
    section, count, _ = ts.plan.get(j, (1, 288, -1))
    gen, payload, *_ = cs.tables(*row, section, count)
    lines = payload.decode().splitlines()[:-3]
    h = lines[0].split()
    factor = Q(int(h[1]), cs.den)
    assert 32 % factor.denominator == 0 and abs(factor) <= Q(3, 16)
    h[1] = str(int(factor * den))
    lines[0] = " ".join(h)
    for p in primes:

        def mod(x):
            return x.numerator * pow(x.denominator, -1, p) % p

        a, b = [int(sy.sqrt_mod(mod(q), p)) for q in (Q(3, 20), Q(11, 84))]
        w, y, z = mod(Q(5, 18)), mod(Q(4, 9)), pow(180 * b, -1, p)
        t = mod(Q(1, 2))
        for k in range(5):
            assert (
                w * ((t - a) ** k + (t + a) ** k) + y * t**k - mod(Q(1, k + 1))
            ) % p == 0
            assert (z * ((t - b) ** k - (t + b) ** k) - mod(moments(k))) % p == 0
        lines.append(" ".join(map(str, [p, a, b, w, y, z, 0])))
    return gen, ("\n".join(lines) + "\n").encode()


def solver(folder, gen):
    # Reuse all signed determinant and Vandermonde operations. Only the
    # distinguished three weights change from (w,y,w) to (z,0,-z).
    src = (dm.here / "cube_sign.cpp").read_text()
    old = "field(weights[k][j == 1]);"
    new = "k ? (j==0 ? field(weights[1][0]) : j==1 ? V{} : sub(V{},field(weights[1][0]))) : field(weights[0][j == 1]);"
    assert src.count(old) == src.count("V I[22];") == 1
    src = src.replace(old, new).replace(
        "V I[22];", "if ((el==0?i:el==1?j:k)==1) continue; V I[22];"
    )
    (folder / "generated.h").write_text(gen)
    (folder / "odd.cpp").write_text(src)
    subprocess.run(
        [
            "g++",
            "-O3",
            "-march=native",
            "-fopenmp",
            "-std=c++17",
            "odd.cpp",
            "-o",
            "odd",
        ],
        cwd=folder,
        check=True,
    )


def compute(folder, payload):
    hashes = []
    for k, p in enumerate(primes):
        name = f"odd-{k}.bin"
        raw = subprocess.check_output(
            ["./odd", str(k), "11", name], input=payload, cwd=folder
        )
        modulus, n, pos, lo, hi = map(int, raw.split())
        assert (
            modulus == p
            and -(2**47) < lo <= hi < 2**47
            and (folder / name).stat().st_size == 12 * n
        )
        hashes.append(sha256((folder / name).read_bytes()).hexdigest())
        assert hashes[-1] == hashes[0]
        if k:
            (folder / name).unlink()


def compare(j, path, odd):
    ref = dm.receipt("cube_sign" if j == 97 else "triangle_sign")
    item = next(r for r in ref["placements"] if r["placement"] == j)
    assert sha256(path.read_bytes()).hexdigest() == item["digest"]
    dtype = np.dtype([("index", "<i4"), ("value", "<i8")])
    a, b = [np.fromfile(x, dtype=dtype) for x in [path, odd]]
    assert np.all(b["index"][1:] > b["index"][:-1])
    assert all(np.max(abs(v["value"])) < 2**47 for v in [a, b])
    k = np.searchsorted(a["index"], b["index"])
    assert len(a) > len(b) and np.array_equal(a["index"][k], b["index"])
    x, y = 11 * b["value"], 3 * a["value"][k]
    assert np.all(abs(x) < abs(y))
    # Exact comparison by the finite set of distinct coefficient pairs.
    u, v = 0, 1
    for aa, bb in zip(abs(x), abs(y)):
        i, n = int(aa), int(bb)
        if v * i > u * n:
            u, v = i, n
    return dict(
        terms=len(b),
        difference_digest=sha256(odd.read_bytes()).hexdigest(),
        max_ratio=str(Q(u, v)),
    )


def flags(j, T, raw):
    _, _, E, _, _, v, _ = raw
    ((size, S, count),) = dm.soft.critical(E)
    assert size == count == 1
    verts = [i for i in range(13) if S >> i & 1]
    A, ix, _, _ = star.quotient(E, 1, verts)
    a, b = dm.soft.mom[verts[-1] - 10]

    def weight(z):
        return [
            (1 if E[i] == d else -1) * (b * z[i, 0] - a * z[i, 1])
            for i, d in zip(ix, A)
        ]

    q = weight(v)
    assert q[0] == q[1] != 0 and q[2] == 0
    out = []
    for i in dm.receipt("disk_map")["classes"][str(j)]["disks"]:
        table, G = dm.dual(T[i])
        (w,) = dm.maps(G, raw[-1])
        z = dm.transport(T[i], table, w, raw, 1)
        out.append([i, [int(t / q[0]) for t in weight(z)]])
        assert weight(z) == [q[0] * t for t in out[-1][1]]
    assert sorted(v for i, v in out) == [[0, 1, 0], [1, 0, 0]]
    return out


def main(args):
    assert all(sy.isprime(p) and p < 2**48 for p in primes)
    assert lcm(*(moments(k).denominator for k in range(5))) == 3780
    assert 11 * den == 3 * cs.den
    bound = den * 3 * 512 * 3 * (384 * 5**5) ** 5 // 16
    candidate = 2**47 * 5**33
    assert prod(primes) > bound + candidate
    rows = ts.placements(args.fold)
    rows[97] = next(cs.p.rows(args.fold))
    assert rows[97][0]["terms"][0]["j"] == 97
    raw = dm.raw(args.soft)
    T = dm.tri.tri(6)
    report = {}
    for j in [204, 97, 286, 292, 295]:
        if args.only and j != args.only:
            continue
        folder = args.cache / str(j)
        folder.mkdir(parents=True, exist_ok=True)
        gen, payload = data(rows[j], j)
        odd = folder / "odd-0.bin"
        if args.cached:
            ref = dm.receipt("disk_split")["classes"][str(j)]
            assert sha256(odd.read_bytes()).hexdigest() == ref["difference_digest"]
        else:
            solver(folder, gen)
            compute(folder, payload)
        path = (
            args.cube / "cube-sign-0.bin"
            if j == 97
            else args.triangle / str(j) / "full-0.bin"
        )
        report[j] = dict(flags=flags(j, T, raw[j]), **compare(j, path, odd))
        print(j, report[j], file=sys.stderr, flush=True)
    return dict(
        primes=primes,
        denominator=den,
        sample_bound=bound,
        candidate_bound=candidate,
        classes=report,
    )


if __name__ == "__main__":
    p = ArgumentParser()
    for key in ("soft", "fold", "cube", "triangle", "cache"):
        p.add_argument(key, type=Path)
    p.add_argument("--cached", action="store_true")
    p.add_argument("--only", type=int)
    print(json.dumps(main(p.parse_args()), indent=2))
