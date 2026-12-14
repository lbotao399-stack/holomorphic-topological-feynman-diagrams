"""Dyadic upper bounds exploiting independent positive gamma shapes."""

import array
import subprocess
from pathlib import Path
from flint import arb, ctx
import mesh_prices as m
import riesz


def tables(path):
    riesz.tables(path)
    ctx.prec = 128
    N = 65536
    L = arb(N) / arb(2).log()
    f = [0] * 8
    g = f.copy()

    def upper(x):
        return int(x.upper().ceil().unique_fmpz())

    for t in range(1, 7681):
        x = arb(t) / 1024
        for j in range(8):
            u = arb(2) ** (j - 3)
            p, q = 1 + 1 / u, 1 + u
            a = L * ((p * x).lgamma() / p - x.lgamma())
            b = L * ((q * x).lgamma() / q - x * x.log())
            assert upper(a) + upper(-a) <= 2 and upper(b) + upper(-b) <= 2
            f.append(upper(a))
            g.append(upper(b))
    with path.open("ab") as out:
        array.array("i", f + g).tofile(out)


def build(base, negative=False):
    target = base / ("caps" if negative else "plus")
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-DMESH_AFFINITY",
            "-O3",
            *(() if negative else ("-DPOSITIVE",)),
            str(m.here / "mesh_prices.cpp"),
            "-o",
            str(target),
        ],
        check=True,
    )
    return target


if __name__ == "__main__":
    m.cli(tables, lambda p: build(p, negative=True), False)
