"""Exact finite-field checks of the exceptional vector columns."""

import runpy
from itertools import chain, combinations, product
from math import comb
from pathlib import Path

common = runpy.run_path(str(Path(__file__).with_name("common.py")))
kernel, vectors, rank, w, add, sign = (
    common[name] for name in ("kernel", "vectors", "rank", "w", "add", "sign")
)
axes = range(1, 5)


def gradient(mode):
    def get(i):
        out = [(1, (i, i))]
        if mode == "quadratic" and i in (1, 2):
            out.append((1, (0, 3 - i)))
        if mode == "linear" and i == 1:
            out.append((1, (0, 0)))
        return tuple(out)

    return get


def normal_columns(p):
    # d z wedge d(R3^p delta R), omitting nonzero normalizing scalars.
    for pair in chain(combinations(axes, 2), ((0, i) for i in axes)):
        col = {}
        for choices in product(axes, repeat=p):
            mon = tuple(sorted((*pair, *choices, *choices, *choices)))
            for k, i in enumerate(mon):
                if i:
                    wedge = 0, i
                    key = wedge, mon[:k] + mon[k + 1 :]
                    add(col, key, sign(wedge))
        yield col


if __name__ == "__main__":
    print("mode: vector homology dimensions at orders 0 to 6")
    for name in ("quadratic", "linear", "pure"):
        vectors.__globals__["gradient"] = gradient(name)
        dims = []
        for j in range(7):
            r = rank(vectors(j))
            cycles = 5 * comb(j + 4, 4) - r
            dims.append(cycles - w(j - 2) + kernel(j - 2))
            assert dims[-1] == (1 if name == "pure" and j % 3 == 0 else 0)
            if dims[-1]:
                assert rank(chain(vectors(j), normal_columns(j // 3))) == r + 10
        print(name, *dims)
    print("normal derivative rank 10 at orders 0, 3, 6 in the pure case")
