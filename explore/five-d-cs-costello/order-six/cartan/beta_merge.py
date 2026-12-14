"""Certified lower prices of the negative merged moments."""

import argparse
import json
import subprocess
import sys
from pathlib import Path
from hashlib import sha256
from tempfile import TemporaryDirectory
from flint import arb, ctx

import beta_mesh as bm
import holder

N = holder.N
K = 112
sweeps = 8
here = Path(__file__).resolve().parent


def table(path):
    ctx.prec = 160
    B = holder.B
    assert N == 2**16 and B == 2**48
    scale = N / arb(2).log()
    density = bm.floor(-scale * (2 * arb.pi() * arb(1).exp()).log() / 2)
    h = holder.constants()
    upper = h[3::3]
    with path.open("w") as out:
        print(density, file=out)
        for a in range(1, 8):
            x, p, _ = bm.factors(a)
            r = bm.floor((2**30) * p)
            assert 2**27 < r < 2**32
            print(bm.floor(scale * x.log()), r, file=out)
        for j in range(N):
            lo, hi = h[1 + 3 * j : 3 + 3 * j]
            val = 2 * B * B // upper[N - j] if j else B
            assert 0 < val < 2 * B
            print(lo, hi, val, file=out)


def build(path):
    exe = path / "beta"
    tab = path / "beta-table"
    table(tab)
    subprocess.run(
        ["g++", "-std=c++17", "-O3", str(here / "beta_merge.cpp"), "-o", str(exe)],
        check=True,
    )
    return exe, tab


def terms(path, H, exe, tab, steps=sweeps):
    argv = [str(exe), str(tab), str(steps), *(f"{i}{j}" for i, j in H)]
    digest = sha256()
    with subprocess.Popen(
        ["zstd", "-dc", str(path)], stdout=subprocess.PIPE
    ) as dc, subprocess.Popen(
        argv, stdin=subprocess.PIPE, stdout=subprocess.PIPE
    ) as price:
        while data := dc.stdout.read(1 << 20):
            digest.update(data)
            price.stdin.write(data)
        price.stdin.close()
        assert dc.wait() == 0 and price.wait() == 0
        n, zeros, hi, lo = map(int, price.stdout.read().split())
    scaled = (hi << 64) + lo
    result = bm.floor(arb(scaled) * 10**20 / ((1 << K) * 512 * arb.pi() ** 3))
    return dict(
        negative=n,
        zero_floors=zeros,
        lower112=scaled,
        lower20=result,
        sha256=digest.hexdigest(),
    )


def verify(base, only=None):
    meta = json.loads((here / "mesh_total.json").read_text())
    out = {}
    with TemporaryDirectory() as d:
        exe, tab = build(Path(d))
        for i, row in meta.items():
            if only is not None and int(i) not in only:
                continue
            q = terms(base / f"{i}.bin.zst", row["edges"], exe, tab)
            assert q["sha256"] == row["sha256"] and q["negative"] == row["negative"]
            out[i] = q
            print(i, q["lower20"], file=sys.stderr, flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("path", type=Path)
    parser.add_argument("--only", nargs="+", type=int)
    args = parser.parse_args()
    print(json.dumps(verify(args.path, args.only), indent=2))
