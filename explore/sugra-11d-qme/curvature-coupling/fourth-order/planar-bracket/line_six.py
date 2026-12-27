"""Exact check of the symmetric rank-one line multiplier through area power 19."""

import os
import shlex
import subprocess
import sys
import tempfile
from argparse import ArgumentParser
from fractions import Fraction
from math import factorial
from pathlib import Path

HERE = Path(__file__).resolve().parent


def compute():
    command = shlex.split(os.environ.get("CXX", "c++"))
    command += ["-std=c++17", "-O3", "-Wall", "-Wextra"]
    prefix = os.environ.get("GMP_PREFIX")
    if not prefix and sys.platform == "darwin":
        for root in (Path("/opt/homebrew"), Path("/usr/local")):
            if (root / "include/gmpxx.h").is_file():
                prefix = str(root)
                break
    if prefix:
        command += [f"-I{prefix}/include", f"-L{prefix}/lib"]
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / "line_six"
        subprocess.run(
            command + [str(HERE / "line_six.cpp"), "-lgmpxx", "-lgmp", "-o", str(exe)],
            check=True,
        )
        cubic = subprocess.check_output([str(exe)], text=True)
        quartic = subprocess.check_output([str(exe), "--quartic"], text=True)
        return cubic + "quartic recurrence\n" + quartic


def coefficients(log, endpoint):
    rows = endpoint.read_text().split("n, PBW, two probes, three probes,", 1)[1]
    old = {
        int(row[0]): Fraction(row[1])
        for row in map(str.split, rows.splitlines())
        if row and row[0].isdigit()
    }
    assert sorted(old) == list(range(7))
    expected = {
        (2 * i + 3 * j + 1, i, j)
        for j in range(0, 7, 2)
        for i in range((18 - 3 * j) // 2 + 1)
    }
    parts = {}
    for line in log.splitlines():
        row = line.split()
        if row[0] == "by-size":
            d, j = map(int, row[1:3])
            values = list(map(Fraction, row[3:]))
            assert len(values) == j and values[0] == 0
            parts[d, j] = sum(values)
        if row[0] != "coefficient":
            continue
        d, i, j = map(int, row[1:4])
        total, exp, normal = map(Fraction, row[4:])
        expected.remove((d, i, j))
        assert total == exp * factorial(d) ** 2
        assert normal == exp * 24**i * (-1536) ** (j // 2)
        if j:
            assert total == parts.pop((d, j))
        else:
            assert exp == Fraction(1, 4**i * factorial(d))
        if j == 2:
            assert exp == old[i]
        if d == 13 and j == 4:
            assert total == Fraction(74269156, 5775)
        if d == 19 and j == 6:
            assert total == Fraction(1280158693241525213, 1052926875)
    assert not expected and not parts


def check(log, endpoint):
    cubic, quartic = log.split("quartic recurrence\n")
    for output in (cubic, quartic):
        coefficients(output, endpoint)

    def selected(output):
        return [
            row
            for row in output.splitlines()
            if row.startswith(("sector ", "coefficient "))
        ]

    def higher(output):
        return [
            row
            for row in output.splitlines()
            if row.startswith("by-size ") and int(row.split()[2]) >= 4
        ]

    assert selected(cubic) == selected(quartic)
    assert len(higher(cubic)) == 5
    for first, second in zip(higher(cubic), higher(quartic), strict=True):
        assert first != second


def signs(log, source):
    q = Fraction
    rows = [row.split() for row in log.splitlines() if row.startswith("coefficient ")]
    line = {}
    for _, degree, _, power, _, _, value in rows:
        terms = line.setdefault(int(degree), [])
        assert int(power) == 2 * len(terms)
        terms.append(q(value))

    def atan(n, count):
        return sum(q((-1) ** k, (2 * k + 1) * n ** (2 * k + 1)) for k in range(count))

    pi = 16 * atan(5, 24) - 4 * atan(239, 9), 16 * atan(5, 25) - 4 * atan(239, 10)
    heat = (source / "soft_distinct.log").read_text().split("\nu6 ")[1].splitlines()[0]
    a, b = map(q, heat.split())
    theta = (source / "reduced.log").read_text().split("\n6 ")[1].splitlines()[0]
    bulk = [[q(3, 400400), q(theta.split()[-1]), a + b * p * p] for p in pi]
    assert b < 0 and 0 < bulk[1][-1] < bulk[0][-1]
    result = []

    def evaluate(name, polys, starts):
        assert all(len(poly) == len(starts) + 1 and poly[-1] != 0 for poly in polys)
        intervals = []
        for i, start in enumerate(starts):
            left, right = start if isinstance(start, tuple) else (start, start + 1)
            assert left < right and (not intervals or intervals[-1][1] < left)
            intervals.append((left, right))
            pair = "+-" if i % 2 == 0 else "-+"
            for v, sign in zip((left, right), pair, strict=True):
                for poly in polys:
                    value = sum(c * v**j for j, c in enumerate(poly))
                    assert value > 0 if sign == "+" else value < 0
            result.append(f"sign {name} {left} {right} {pair}")
        return intervals

    previous = []
    bounds = [
        [202],
        [58],
        [26],
        [14, 643],
        [9, 172],
        [(6, q(69, 10)), 72],
        [5, 39, 1388],
    ]
    for n, starts in enumerate(bounds):
        degree = 7 + 2 * n
        current = evaluate(f"line {degree}", [line[degree]], starts)
        for i, (left, right) in enumerate(previous):
            assert current[i][1] <= left
            if i + 1 < len(current):
                assert right <= current[i + 1][0]
        previous = current
    evaluate("bulk 13", bulk, [(q(69, 10), 7), 400])
    for values in bulk:
        assert values[0] == line[13][0]
        linear = values[1] - line[13][1]
        quadratic = values[2] - line[13][2]
        assert linear == -q(1760376946, 3043753628540625)
        assert quadratic > 0
        assert 304 < -linear / quadratic < 305
    result.append("sign Wilson 13 304 305 -+")
    return "\n".join(result) + "\n"


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source",
        type=Path,
        default=HERE,
        help="directory of the three reference logs",
    )
    parser.add_argument(
        "--check", type=Path, help="verify stored coefficients and signs only"
    )
    args = parser.parse_args()
    log = args.check.read_text().split("sign line ", 1)[0] if args.check else compute()
    check(log, args.source / "endpoint.log")
    output = log + signs(log.split("quartic recurrence")[0], args.source)
    if args.check:
        assert args.check.read_text() == output
    print(output, end="")
