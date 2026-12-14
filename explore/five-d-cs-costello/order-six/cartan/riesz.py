"""Directed Gamma tables and projective Riesz estimates."""

import array, json, subprocess, sys
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256
from flint import arb, ctx
import holder

here = Path(__file__).resolve().parent


def tables(path):
    ctx.prec = 128
    lo = [0]
    hi = [0]
    ent = [0]
    N = 1 << 16
    factor = N / arb(2).log()

    def ceil(x):
        return int(x.upper().ceil().unique_fmpz())

    for i in range(1, 7681):
        x = arb(i) / 1024
        y = factor * x.lgamma()
        lo.append(-ceil(-y))
        hi.append(ceil(y))
        z = factor * x * x.log()
        assert ceil(z) + ceil(-z) <= 2
        ent.append(ceil(z))
    with path.open("wb") as f:
        array.array("i", lo + hi + ent).tofile(f)
        array.array("Q", holder.constants()[3::3]).tofile(f)


def price(row):
    g, m, p, n, s, t, a, b, hi, lo = map(int, row.split())
    # 314159/100000 < π
    unscaled = (hi << 64) + lo
    upper = -(-unscaled * 10**29 // (512 * 314159**3 << 96))
    return dict(
        group=g,
        expanded_variation=m,
        positive=p,
        negative=n,
        positive_weight=s,
        negative_weight=t,
        mesh_7=a,
        mesh_40=b,
        upper96=unscaled,
        upper14=upper,
    )


def run(exe, tab, H, path, out=None):
    argv = [str(exe), str(tab), *(f"{i}{j}" for i, j in H)]
    digest = sha256()
    with subprocess.Popen(
        ["zstd", "-dc", str(path)], stdout=subprocess.PIPE
    ) as dc, subprocess.Popen(
        argv, stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=out
    ) as solver:
        while block := dc.stdout.read(1 << 20):
            digest.update(block)
            solver.stdin.write(block)
        solver.stdin.close()
        assert dc.wait() == 0 and solver.wait() == 0
        ans = price(solver.stdout.read())
    return dict(sha256=digest.hexdigest(), **ans)


def build(root):
    exe = root / "orbit"
    tab = root / "prices"
    tables(tab)
    subprocess.run(
        ["g++", "-O3", "-std=c++17", str(here / "riesz_orbit.cpp"), "-o", str(exe)],
        check=True,
    )
    return exe, tab


def total(rows):
    # Include only already proved negative margins here.
    upper = sum(d["upper14"] for d in rows.values())
    margins = {"1153": 1942, "1333": 3141, "1783": 2980, "1151": 13730, "1213": 4602}
    T = upper * 10**6 - 25381732263765 - sum(margins.values()) * 10**7
    from fractions import Fraction as F
    from math import ceil

    top = (
        F(T, 6 * 10**20)
        - F(3261482016059593, 1482902733312000000)
        + F(101866583257931, 482061079019520000) * F(355, 113) ** 2
    )
    # Use pi < 355/113 for the combined, positive coefficient of pi^2.
    seventh = top + F(50851, 40824000) - F(130727, 1114767360) * F(355, 113) ** 2
    assert top < 0 and seventh < 0
    return dict(
        lifted=len(rows),
        positive=sum(r["positive"] for r in rows.values()),
        negative=sum(r["negative"] for r in rows.values()),
        subtotal14=upper,
        cut20=-25381732263765,
        other_negative13=margins,
        total20=T,
        coefficient12=ceil(top * 10**12),
        seventh12=ceil(seventh * 10**12),
        disks=rows,
    )


def verify(path):
    import atlas

    info = atlas.records("atlas")["disks"]
    disks = atlas.disks()
    assert set(info) == set(map(str, disks))
    rows = {}
    with TemporaryDirectory() as temp:
        exe, tab = build(Path(temp))
        for i in disks:
            source = Path(path) / f"{i}.bin.zst"
            result = run(exe, tab, atlas.columns(i), source, subprocess.DEVNULL)
            meta = info[str(i)]
            assert result["sha256"] == meta["sha256"]
            assert (
                result["positive_weight"] - result["negative_weight"]
                == meta["unit_value"]
            )
            rows[str(i)] = result
            print(i, result["positive"], result["upper14"], file=sys.stderr, flush=True)
    return total(rows)


if __name__ == "__main__":
    print(json.dumps(verify(sys.argv[1]), indent=2))
