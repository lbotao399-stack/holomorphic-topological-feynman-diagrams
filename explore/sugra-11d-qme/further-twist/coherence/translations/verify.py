"""Verify relative ranks and the image of the planar translation area."""

import argparse
import subprocess
from collections import Counter
from functools import cache
from pathlib import Path


@cache
def dimensions(r, cap):
    # Expand exterior characters, keeping at most cap linear Hamiltonians.
    table = Counter({(0, 0, 0): 1})
    if cap >= 1:
        table.update({(1, -1, -1): 1, (1, -1, 1): 1})
    if cap == 2:
        table[2, -2, 0] = 1
    for h in range(3, r + cap + 3):
        for i in range(-h, h + 1, 2):
            table.update(
                {
                    (j + 1, w + h - 2, t + i): size
                    for (j, w, t), size in table.items()
                    if w + h - 2 <= r
                }
            )
    out = Counter()
    for n in range(r + 2 * cap + 1):
        out[n] = table[n, r, 0] - table[n, r, 2]
        assert out[n] >= 0
    return +out


def check(exe, prime, cap, r, n, bound):
    dim = dimensions(r, cap)
    assert 0 <= bound <= min(dim[n], dim[n - 1])
    cmd = [str(exe), *map(str, (r, n, prime, bound, cap))]
    line = subprocess.check_output(cmd, text=True).strip()
    prefix = (
        f"cap {cap} weight {r} degree {n} dimensions {dim[n]} {dim[n - 1]}"
        f" rank {bound} mod {prime} projected "
    )
    assert line.startswith(prefix), (cmd, prefix, line)
    print(line, flush=True)
    return bound


def run(exe, prime):
    # (translation cap, weight, lowest tested degree, possible homology)
    targets = [
        (2, 8, 2, {7: 1}),
        (2, 14, 2, {9: 1}),
        (2, 18, 2, {}),
        (2, 20, 2, {}),
        (2, 22, 2, {9: 1}),
        (0, 24, 2, {7: 3}),
        (2, 26, 13, {}),
        (2, 30, 17, {}),
        (2, 32, 16, {}),
        (2, 24, 2, {}),
        (2, 28, 12, {}),
    ]
    full = dimensions(22, 2)
    part = dimensions(22, 1)
    quotient = dimensions(24, 0)
    for n in range(1, max(max(full), max(part), 2 + max(quotient)) + 1):
        assert full[n] == part[n] + quotient[n - 2]
    incoming = check(exe, prime, 1, 22, 10, 1503)
    outgoing = check(exe, prime, 1, 22, 9, 3235)
    assert incoming + outgoing == part[9]
    print("weight 22 cap 1 H9 = 0", flush=True)
    for cap, r, low, possible in targets:
        dim = dimensions(r, cap)
        assert min(dim) >= 2
        incoming = 0
        for n in range(max(dim), low - 1, -1):
            if dim[n] == 0:
                assert incoming == 0
                continue
            needed = dim[n] - incoming - possible.get(n, 0)
            outgoing = check(exe, prime, cap, r, n, needed)
            assert incoming + outgoing + possible.get(n, 0) == dim[n]
            incoming = outgoing
        if low == 2:
            chi = sum((-1) ** n * size for n, size in dim.items())
            assert len(possible) <= 1
            assert chi == sum((-1) ** n * size for n, size in possible.items())
            print("weight", r, "cap", cap, "Euler", chi, "homology", possible)
        else:
            assert not possible
            print("weight", r, "cap", cap, "zero in degrees >=", low)
    print("weight 24 H7 -> weight 22 H9 by area: rank 1, kernel 2")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    parser.add_argument("prime", type=int, choices=[239, 251])
    args = parser.parse_args()
    run(args.executable.resolve(strict=True), args.prime)
