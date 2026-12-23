"""Two-point jet ranks and the low planar coefficient groups."""

import os
import sys
from collections import Counter
from itertools import combinations_with_replacement
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
RANKS = BASE.parent / "further-twist" / "coherence" / "translations" / "ranks.cpp"


def small(exe):
    # Absolute scalar weights are also covered by toric.log. Here the
    # computations are on the positive fields, without translations.
    for w, degrees in {
        4: (1, 2, 3, 4, 6),
        6: (1, 4),
        8: (3, 6),
        10: (1, 4),
        12: (3, 6),
        14: (1, 4),
    }.items():
        ranks = Counter()
        dim = Counter()
        for k in range(2, max(degrees) + 2):
            line = check_output(
                [str(exe), str(w), str(k), "251", "-1", "0"], text=True
            ).split()
            assert line[1:6] == ["0", "weight", str(w), "degree", str(k)]
            dim[k], dim[k - 1], ranks[k] = map(int, (line[7], line[8], line[10]))
        for j in degrees:
            print("positive", w, j, dim[j], ranks[j], ranks[j + 1])
            assert dim[j] == ranks[j] + ranks[j + 1]


def pair(exe):
    for W in (8, 12, 16):
        m = 1
        while m <= 31 - W:
            hi = m + (4 if (W, m) in ((8, 9), (16, 1)) else 0)
            d = Counter()
            ranks = Counter()
            for n in (3, 5, 6):
                raw = check_output(
                    [str(exe), str(W), str(n), str(m), str(hi)], text=True
                ).strip()
                t = raw.split()
                assert t[:8] == [
                    "weight",
                    str(W),
                    "jet",
                    str(m),
                    str(hi),
                    "degree",
                    str(n),
                    "dimensions",
                ]
                if n == 6:
                    assert d[5] == int(t[9])
                d[n], d[n - 1], ranks[n] = map(int, (t[8], t[9], t[11]))
                print(raw, flush=True)
            assert d[2] == ranks[3] and d[5] == ranks[5] + ranks[6]
            m = hi + 2


def coefficients():
    # Cubic cyclic normal algebra. The even variable of (1,1) is v.
    modes = [(1, 1)] + [
        (i, t + 2 - i)
        for t in range(1, 5)
        for i in range(t + 3)
        if (2 * i - t - 2) % 3 == 0
    ]
    idx = {x: i for i, x in enumerate(modes)}
    diffs = [Counter() for x in modes]
    for i, (a, b) in enumerate(modes):
        for j, (c, d) in enumerate(modes):
            k = idx.get((a + c - 1, b + d - 1))
            if k is not None:
                diffs[k][i, j] = a * d - b * c

    def derivative(xs):
        out = Counter()
        for j, t in enumerate(xs):
            for (odd, even), f in diffs[t].items():
                out[odd, tuple(sorted(xs[:j] + xs[j + 1 :] + (even,)))] += f
        return out

    def rank(cols):
        piv = {}
        for col in cols:
            b = Counter(col)
            while b:
                i = max(b)
                v = b.pop(i) % 1009
                if not v:
                    continue
                if i not in piv:
                    piv[i] = {
                        x: c * pow(v, -1, 1009) % 1009 for x, c in b.items() if c % 1009
                    }
                    break
                for x, c in piv[i].items():
                    b[x] -= v * c
        return len(piv)

    source = {
        ((2, 2), (2, 2)): 4,
        ((1, 1), (3, 3)): 3,
        ((0, 3), (4, 1)): -12,
        ((3, 0), (1, 4)): -12,
    }
    for j in (1, 2, 3):
        mon = [
            xs
            for xs in combinations_with_replacement(range(len(modes)), j)
            if tuple(sum(modes[t][k] for t in xs) for k in range(2)) == (j + 2, j + 2)
        ]
        columns = [derivative(xs) for xs in mon]
        r = rank(columns)
        print("normal scalar", j, len(mon), r)
        assert len(mon) - r == int(j > 1)
        if j > 1:
            z = Counter()
            for pair, c in source.items():
                xs = (0,) * (j - 2) + tuple(sorted(idx[t] for t in pair))
                assert xs in mon
                z.update({k: v * c for k, v in derivative(xs).items()})
            assert not any(z.values())


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    coefficients()
    with TemporaryDirectory() as tmp:
        folder = Path(tmp)
        cxx = [os.environ.get("CXX", "c++"), "-O3", "-std=c++20", "-ffp-contract=off"]
        command = cxx + [str(RANKS), "-o", str(folder / "small")]
        run(command, check=True)
        small(folder / "small")
        lib, sep, _ = (
            (BASE / "planar-chains.cpp").read_text().partition("\nint main(int argc")
        )
        assert sep and "struct Stream" in lib
        (folder / "plane-library.hpp").write_text(lib + "\n")
        command = cxx + [
            "-I",
            tmp,
            "-I",
            str(BASE),
            str(HERE / "plane-pair.cpp"),
            "-o",
            str(folder / "pair"),
        ]
        command += (
            ["-framework", "Accelerate"] if sys.platform == "darwin" else ["-lblas"]
        )
        run(command, check=True)
        pair(folder / "pair")
