"""Moving-frame restrictions on the seventh-order absolute obstruction."""

import importlib.util
import os
import re
import subprocess
import sys
from itertools import combinations, product
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]


def compile_code(source, binary):
    subprocess.run(
        [
            os.environ.get("CXX", "c++"),
            "-std=c++20",
            "-O3",
            "-ftrapv",
            str(source),
            "-o",
            str(binary),
        ],
        check=True,
    )


def six_inputs(binary):
    folder = ROOT / "curvature-coupling" / "third-order" / "uniqueness"
    compile_code(folder / "six.cpp", binary)
    spec = importlib.util.spec_from_file_location("six_inputs", folder / "six.py")
    six = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(six)
    original = six.encode

    def adjusted(w, points, scalar):
        det, _ = six.inverse([p for p, _ in points[:5]])
        assert det % six.P
        return original(w, points, scalar * pow(det, 4, six.P) % six.P)

    six.encode = adjusted
    old_args = sys.argv
    try:
        sys.argv = [str(folder / "six.py"), str(binary)]
        print("principal weight 55 prime", six.P)
        for w in (1, 3, 5):
            result = six.run(w)
            print("determinant exponent", (13 + w) // 2, result)
            assert result["dimension"] == result["rank"]
    finally:
        sys.argv = old_args


def planar(binary):
    folder = ROOT / "further-twist" / "coherence" / "translations"
    compile_code(folder / "ranks.cpp", binary)
    results = {}
    prime = 251
    for w in range(2, 17, 2):
        # Beyond two translations and the four possible cubics each further
        # slot costs at least two. Thus n <= 6+(w-2)/2.
        dim = {}
        rank = {}
        for n in range(2, 6 + (w - 2) // 2 + 1):
            out = subprocess.check_output(
                [str(binary), str(w), str(n), str(prime)], text=True
            )
            match = re.fullmatch(
                rf"cap 2 weight {w} degree {n} dimensions (\d+) (\d+) rank "
                rf"(\d+) mod {prime} projected \d+ blocks \d+ entries\n",
                out,
            )
            assert match
            d, target, k = map(int, match.groups())
            assert target == dim.get(n - 1, 0)
            dim[n] = d
            rank[n] = k
        residual = {n: d - rank[n] - rank.get(n + 1, 0) for n, d in dim.items()}
        assert min(residual.values()) >= 0
        possible = {n: b for n, b in residual.items() if b}
        assert possible == {8: {7: 1}, 14: {9: 1}}.get(w, {})
        print(
            "weight",
            w,
            "degrees from 2 dimensions",
            *dim.values(),
            "ranks",
            *rank.values(),
            "upper bounds",
            possible,
        )
        results[w] = set(possible)
    results[0] = {0, 4}
    results[-2] = {2}
    return results


def degrees(relative):
    frames = {
        sum(subset)
        for length in range(5)
        for subset in combinations((3, 5, 7, 9), length)
    }
    assert {11, 27}.isdisjoint(frames)
    puncture = {9 - 11 + a for a in (0, 7, 9, 16)}
    assert puncture.isdisjoint({1, 3, 10})
    excluded = {23 - d for d in (2, 4, 11)}
    print("frame degrees", *sorted(frames))
    print("puncture degrees", *sorted(puncture))
    cases = []
    for r, h, a in product(range(3, 13), range(1, 13), sorted(frames)):
        if (h + 1) * (h + 2) // 2 > r:
            continue
        groups = relative[2 * (11 - r)]
        n = 6 + 2 * r - a - h
        if n not in groups and n - 3 not in groups:
            continue
        cases.append((r, h, a, n))
        if a in excluded:
            print("R h a n", r, h, a, n, "lower global zero", 23 - a)
        else:
            assert n not in groups and n - 7 not in groups
            assert a + 3 not in frames or a + 3 in excluded
            print("R h a n", r, h, a, n, "planar frame comparison", a + 3)
    assert len(cases) == 7


def main():
    if not __debug__:
        raise RuntimeError("Assertions are required")
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        six_inputs(directory / "six")
        degrees(planar(directory / "ranks"))


if __name__ == "__main__":
    main()
