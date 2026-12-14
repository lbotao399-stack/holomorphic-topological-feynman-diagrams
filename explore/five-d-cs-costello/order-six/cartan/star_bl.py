"""Geometric Brascamp-Lieb upper for the loss at each Riesz step."""

import array
import subprocess
from flint import arb, ctx
import affinity
import mesh_prices as m


def tables(path):
    affinity.tables(path)
    ctx.prec = 128
    L = arb(65536) / arb(2).log()

    def upper(x):
        y = int(x.upper().ceil().unique_fmpz())
        assert x > y - 2
        return y

    ldet = [0] + [-upper(-L * (arb(1) + arb(j) / 4096).log()) for j in range(1, 4096)]
    logi = [0, 0] + [upper(L * arb(j).log()) for j in range(2, 7681)]
    c = (2 * arb.pi()).log() / 2
    tail = [0]
    for j in range(1, 7681):
        x = arb(j) / 1024
        tail.append(upper(L * (x.lgamma() - (x - arb(1) / 2) * x.log() + x - c)))
    old = path.read_bytes()
    offset = 7681 * 8 * 2 * 4
    path.write_bytes(
        old[:-offset] + array.array("i", ldet + tail + logi).tobytes() + old[-offset:]
    )


def build(base):
    target = base / "plus"
    subprocess.run(
        [
            "g++",
            "-std=c++17",
            "-DMESH_AFFINITY",
            "-DMESH_GEOMETRIC",
            "-DPOSITIVE",
            "-O3",
            str(m.here / "mesh_prices.cpp"),
            "-o",
            str(target),
        ],
        check=True,
    )
    return target


if __name__ == "__main__":
    m.cli(tables, build, True)
