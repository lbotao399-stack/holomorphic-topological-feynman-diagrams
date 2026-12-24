"""Fresh-column and flag support in the six-spinor comparison."""

import sys
from itertools import combinations_with_replacement, product
from pathlib import Path
from runpy import run_path
from subprocess import run
from tempfile import TemporaryDirectory

assert __debug__
here = Path(__file__).resolve().parent
w = Path(sys.argv.pop()) if len(sys.argv) > 1 else here
sys.path.insert(0, str(w.parent / "twelve"))
import prepare  # isort: skip  # noqa: F401

import transport as tr

tr.dual = lambda v: tuple(9 - i for i in v[::-1])


def minima(h):
    types = {v for v in tr.targets(tr.rows(), h, ()) if v[-1] >= 0}
    if h >= 6:
        for arr in combinations_with_replacement(range(10 + h), 5):
            v = arr[::-1]
            _, b, c, d, e = tr.dual(v)
            s = sum(tr.dual(v))
            p = sum(max(i, 0) for i in tr.dual(v))
            if s < h or p - s > h:
                continue
            if h == 6 and (d >= 3 or e >= 2 or b >= 5 and p >= 13):
                continue
            if h == 7 and (c >= 5 or e >= 3 or b >= 6 and c >= 4):
                continue
            types.add(v)
    return tuple(map(min, zip(*types)))


def flags(bounds):
    for shift in (0, 1):
        possible = set()
        for extra in (2, 3):
            for h, lower in enumerate(bounds):
                Q = 22 - shift - extra - h
                for s, r in product(range(5), range(3)):
                    M = Q - 19 + 5 - 2 * s - 4 * r
                    if M < 0:
                        continue
                    b = extra + s + r
                    if b < 5:
                        if 3 + M + s + r < lower[b]:
                            continue
                        if Q + 2 - s - r < sum(lower[b:]):
                            continue
                        if b >= 3 and (3 + M + r) * (5 - b) + s < sum(lower[b:]):
                            continue
                    assert r == 0 and h <= 3
                    # Removing one active D leaves the old momentum strips and the other D.
                    free = extra + s - 1
                    width = 3 + M + s - 1
                    assert (
                        free == 3
                        and 9 - width >= 2 + h
                        or free == 4
                        and h < 2
                        and 9 - width >= 3 + h
                    )
                    possible.add((extra, h, s))
        print("flags", shift, len(possible), *sorted(possible))


def main():
    bounds = list(map(minima, range(8)))
    data = [" ".join(map(str, row)) for row in bounds]
    for h, row in enumerate(bounds):
        print("minima", h, *row)
    flags(bounds)
    blocks = run_path(str(w / "vector.py"))["K"]()
    for (H, d), items in blocks.items():
        for _, _, a, g in items:
            data.append(" ".join(map(str, (H, d, *a, *g))))
    print("vectors section strips tested residual")
    with TemporaryDirectory() as tmp:
        binary = str(Path(tmp) / "six-tail")
        run(
            ["c++", "-O3", "-std=c++20", str(here / "six-tail.cpp"), "-o", binary],
            check=True,
        )
        result = run(
            [binary],
            input="\n".join(data) + "\n",
            text=True,
            capture_output=True,
            check=True,
        )
        print(result.stdout, end="")
        assert sum(int(x.split()[-1]) for x in result.stdout.splitlines()) == 18


if __name__ == "__main__":
    main()
